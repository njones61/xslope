"""ChatGPT plan usage: Sign in with ChatGPT for the Studio assistant.

OpenAI lets an open-source app that runs on the user's own computer spend the
user's ChatGPT plan (Plus, Pro) instead of an API key: the user signs in once in
the browser, the app holds an OAuth token pair, and the assistant's requests go to
the public Responses API with that token. No API key, no OpenAI developer account;
the app registers itself as a "user-defined agent" on its first sign-in. The
protocol is OpenAI's "ChatGPT plan usage for open-source apps"
(developers.openai.com/siwc/token-sharing-open-source); the constants below are
its documented endpoints and values.

What this module holds:

* :class:`ChatGPTPlan` -- the sign-in (authorization code + PKCE through a
  loopback listener on 127.0.0.1), the token pair (the refresh token in the OS
  keychain, rotated on every refresh; the short-lived access token in memory),
  the issued client ID and per-install host ID (settings), and sign-out
  (revocation).
* :func:`completion` -- a stand-in for ``litellm.completion`` that the assistant's
  agent loop calls for this provider. The loop keeps its OpenAI chat-format
  history; this translates it to a streamed Responses request (``store: false``,
  ``stream: true``, the system prompt as ``instructions``, function tools grouped
  in a namespace, images as ``input_image``), reads the stream, and hands back a
  reply in the shape ``litellm`` returns: ``choices[0].message`` with its text and
  tool calls, and ``usage``.
* :func:`list_plan_models` -- the models the signed-in account may use.

Errors the plan route returns are raised as :class:`PlanError`, carrying OpenAI's
error code, so the assistant can say what happened and what to do (a usage limit
points to ChatGPT Settings -> Usage).
"""

from __future__ import annotations

import base64
import hashlib
import json
import os
import secrets
import threading
import time
import types
import urllib.parse
import uuid
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

# --- OpenAI's documented values ---------------------------------------------
AUTHORIZE_URL = "https://auth.openai.com/api/accounts/authorize"
TOKEN_URL = "https://auth.openai.com/api/accounts/oauth/token"
REVOKE_URL = "https://auth.openai.com/api/accounts/oauth/revoke"
#: The API the token is issued for, sent as ``resource`` on every token request.
RESOURCE = "https://api.openai.com/v1"
RESPONSES_URL = RESOURCE + "/responses"
MODELS_URL = RESOURCE + "/models"
SCOPE = "openid profile email offline_access resource.invoke chatgpt.tokens.use.direct"
#: The scope without which the sign-in identifies the user but cannot spend the plan.
PLAN_SCOPE = "chatgpt.tokens.use.direct"
#: The client ID a first sign-in registers through; the callback returns the issued one.
FIRST_CLIENT = "dynamic_agent_client"
#: What the user sees the app called when they approve it.
AGENT_NAME = "XSLOPE Studio"
#: The loopback port tried first (OpenAI's examples use it); any free port works.
PREFERRED_PORT = 1455
CALLBACK_PATH = "/auth/callback"
#: Where a user manages the plan's usage and its per-app limits.
USAGE_URL = "https://chatgpt.com/settings/usage"

#: Refresh errors after which the stored grant is gone and the user signs in again.
_TERMINAL_REFRESH = {"invalid_grant", "invalid_refresh_token", "token_expired",
                     "refresh_token_expired", "refresh_token_invalidated",
                     "refresh_token_reused", "invalid_client"}

#: Seconds before an access token's expiry at which it is refreshed anyway.
_EARLY = 120

_KEYRING_REFRESH = "chatgpt_refresh_token"


class PlanError(Exception):
    """An error from the plan route, with OpenAI's ``code`` (or ``None``)."""

    def __init__(self, message, code=None, status=None):
        super().__init__(message)
        self.code = code
        self.status = status


class SignInNeeded(PlanError):
    """There is no usable sign-in: never signed in, signed out, or the grant was
    revoked or expired. The user signs in again from the assistant's Settings."""


def _b64url(raw):
    return base64.urlsafe_b64encode(raw).rstrip(b"=").decode("ascii")


def _debug(event, **fields):
    """Append one line to the file named by XSLOPE_CHATGPT_DEBUG, if set: a
    diagnostic of the sign-in steps. It never records a code or a token."""
    path = os.environ.get("XSLOPE_CHATGPT_DEBUG")
    if not path:
        return
    try:
        with open(path, "a", encoding="utf-8") as f:
            f.write(json.dumps({"t": time.strftime("%H:%M:%S"), "event": event,
                                **fields}, default=str) + "\n")
    except OSError:
        pass


def _oauth_code(body):
    """The ``error`` code of a token-endpoint reply (flat OAuth or nested)."""
    err = body.get("error") if isinstance(body, dict) else None
    return err.get("code") if isinstance(err, dict) else err


def _exchange_refusal(r, body, callback_scope=None):
    """The message for a refused code exchange: the status, OpenAI's code and
    its own reason, whether the browser step granted plan use, and the request
    ID, so the user (or support) can tell what OpenAI objected to."""
    code = _oauth_code(body)
    reason = None
    if isinstance(body, dict):
        err = body.get("error")
        reason = (body.get("error_description")
                  or (err.get("message") if isinstance(err, dict) else None)
                  or body.get("detail") or body.get("message"))
    text = f"OpenAI refused the sign-in (HTTP {r.status_code}"
    text += f", {code})." if code else ")."
    if reason:
        reason = str(reason).strip()
        text += f" OpenAI's reason: {reason}" + ("" if reason[-1:] in ".!?" else ".")
    if callback_scope is not None and PLAN_SCOPE not in callback_scope.split():
        text += " This ChatGPT account did not grant ChatGPT plan use."
    rid = None
    try:
        rid = r.headers.get("x-request-id") or r.headers.get("openai-request-id")
    except Exception:
        pass
    if rid:
        text += f" (request {rid})"
    return text


def _jwt_claims(token):
    """The claims of a JWT, decoded without checking its signature: used only for
    the account's display name and the sign-in's nonce, never as a credential."""
    try:
        payload = token.split(".")[1]
        payload += "=" * (-len(payload) % 4)
        return json.loads(base64.urlsafe_b64decode(payload.encode("ascii")))
    except Exception:
        return {}


def _settings(settings=None):
    if settings is not None:
        return settings
    from PySide6.QtCore import QSettings
    return QSettings("XSlope", "XSlope Studio")


def _keyring():
    try:
        import keyring
        return keyring
    except Exception:
        return None


def _http():
    import httpx
    return httpx


# One access token per process, shared by every ChatGPTPlan object (the settings
# dialog and the assistant make their own), and one refresh at a time: refresh
# tokens rotate, so two refreshes racing would spend the same token twice.
_TOKEN_LOCK = threading.Lock()
_ACCESS = {"token": None, "expires": 0.0}


class ChatGPTPlan:
    """The sign-in and its tokens. Cheap to construct; state lives in settings, the
    keychain, and the process-wide access-token cache."""

    def __init__(self, settings=None):
        self._s = _settings(settings)

    # --- what is stored -----------------------------------------------------
    def host_id(self):
        """This installation's host ID, generated once and kept: OpenAI's
        ``ext_agent_host_id``, an opaque identifier of the app install (not a
        credential, and nothing about the user)."""
        hid = str(self._s.value("ai/chatgpt/host_id", "") or "").strip()
        if not hid:
            hid = f"urn:uuid:{uuid.uuid4()}"
            self._s.setValue("ai/chatgpt/host_id", hid)
        return hid

    def client_id(self):
        """The client ID OpenAI issued at the first sign-in, or ``""``."""
        return str(self._s.value("ai/chatgpt/client_id", "") or "").strip()

    def account(self):
        """The signed-in account's email (or name), for display; ``""`` if none."""
        return str(self._s.value("ai/chatgpt/account", "") or "")

    def plan_enabled(self):
        """True when the sign-in granted plan usage (the scope check)."""
        v = self._s.value("ai/chatgpt/plan", False)
        return v if isinstance(v, bool) else str(v).lower() in ("true", "1")

    def welcomed(self):
        v = self._s.value("ai/chatgpt/welcomed", False)
        return v if isinstance(v, bool) else str(v).lower() in ("true", "1")

    def set_welcomed(self):
        self._s.setValue("ai/chatgpt/welcomed", True)

    def _refresh_token(self):
        kr = _keyring()
        raw = None
        if kr is not None:
            try:
                raw = _keyring_get(kr)
            except Exception:
                raw = None
        if not raw:
            raw = self._s.value("ai/chatgpt/refresh_fallback", "") or ""
        return str(raw or "").strip()

    def _store_refresh_token(self, token):
        kr = _keyring()
        if kr is not None:
            try:
                _keyring_delete(kr)
                if token:
                    _keyring_set(kr, token)
                self._s.remove("ai/chatgpt/refresh_fallback")
                return
            except Exception:
                pass
        # No keychain: kept in the app's settings (the dialog says so).
        if token:
            self._s.setValue("ai/chatgpt/refresh_fallback", token)
        else:
            self._s.remove("ai/chatgpt/refresh_fallback")

    def signed_in(self):
        """True when a refresh token and its issued client ID are held."""
        return bool(self.client_id() and self._refresh_token())

    def _forget(self):
        """Drop the grant (the issued client ID and host ID stay: a later sign-in
        reuses them, as OpenAI asks)."""
        self._store_refresh_token("")
        self._s.remove("ai/chatgpt/account")
        self._s.remove("ai/chatgpt/plan")
        with _TOKEN_LOCK:
            _ACCESS.update(token=None, expires=0.0)

    # --- tokens ---------------------------------------------------------------
    def _keep(self, payload, nonce=None):
        """Store a token response; returns whether plan usage was granted."""
        access = payload.get("access_token")
        refresh = payload.get("refresh_token")
        if not access:
            raise PlanError("OpenAI returned no access token.")
        if refresh:
            self._store_refresh_token(refresh)
        expires = float(payload.get("expires_in") or 3600)
        with _TOKEN_LOCK:
            _ACCESS.update(token=access, expires=time.time() + expires)
        id_token = payload.get("id_token")
        if id_token:
            claims = _jwt_claims(id_token)
            if nonce is not None and claims.get("nonce") not in (None, nonce):
                raise PlanError("The sign-in did not match this request (nonce).")
            who = claims.get("email") or claims.get("name") or ""
            if who:
                self._s.setValue("ai/chatgpt/account", str(who))
        scopes = str(payload.get("scope") or "")
        if scopes:
            granted = PLAN_SCOPE in scopes.split()
        else:
            granted = PLAN_SCOPE in str(_jwt_claims(access).get("scope") or "").split()
        self._s.setValue("ai/chatgpt/plan", bool(granted))
        return granted

    def access_token(self, token_url=None):
        """A current access token, refreshed when it is about to expire.

        Raises :class:`SignInNeeded` when there is no sign-in or OpenAI no longer
        honors it (the stored grant is dropped), :class:`PlanError` otherwise."""
        with _TOKEN_LOCK:
            if _ACCESS["token"] and time.time() < _ACCESS["expires"] - _EARLY:
                return _ACCESS["token"]
        refresh = self._refresh_token()
        client = self.client_id()
        if not (refresh and client):
            raise SignInNeeded("Sign in with ChatGPT to use your ChatGPT plan.")
        with _TOKEN_LOCK:
            # Another thread may have refreshed while this one waited.
            if _ACCESS["token"] and time.time() < _ACCESS["expires"] - _EARLY:
                return _ACCESS["token"]
            httpx = _http()
            try:
                r = httpx.post(token_url or TOKEN_URL, data={
                    "grant_type": "refresh_token", "client_id": client,
                    "refresh_token": refresh, "resource": RESOURCE}, timeout=30)
            except Exception as exc:
                raise PlanError(f"Could not reach OpenAI to renew the sign-in "
                                f"({exc.__class__.__name__}).") from exc
            body = _json(r)
            if r.status_code != 200:
                code = body.get("error") if isinstance(body, dict) else None
                if code in _TERMINAL_REFRESH or r.status_code == 401:
                    _ACCESS.update(token=None, expires=0.0)
                    self._store_refresh_token("")
                    self._s.remove("ai/chatgpt/plan")
                    raise SignInNeeded("The ChatGPT sign-in has ended. Sign in with "
                                       "ChatGPT again in the assistant's Settings.",
                                       code=code, status=r.status_code)
                raise PlanError(f"OpenAI did not renew the sign-in (HTTP "
                                f"{r.status_code}).", code=code, status=r.status_code)
        self._keep(body)
        with _TOKEN_LOCK:
            return _ACCESS["token"]

    # --- sign-in --------------------------------------------------------------
    def authorize_url(self, redirect_uri, state, nonce, challenge, client=None):
        """The browser URL that starts the sign-in. ``client`` is an issued client
        ID to sign in with (default: the saved one; none means a first sign-in,
        which registers the app by name)."""
        client = client or self.client_id()
        params = {"client_id": client or FIRST_CLIENT}
        if not client:
            params["agent_name_hint"] = AGENT_NAME
        params.update({
            "ext_agent_host_id": self.host_id(),
            "response_type": "code",
            "redirect_uri": redirect_uri,
            "scope": SCOPE,
            "resource": RESOURCE,
            "state": state,
            "nonce": nonce,
            "code_challenge": challenge,
            "code_challenge_method": "S256",
        })
        return AUTHORIZE_URL + "?" + urllib.parse.urlencode(
            params, quote_via=urllib.parse.quote)

    def sign_in(self, open_browser, cancelled=lambda: False, timeout=600,
                token_url=None, port=None):
        """Sign in: open the browser at OpenAI, wait for its redirect to a
        loopback listener, exchange the code, keep the tokens.

        ``open_browser(url)`` shows the URL (the dialog passes the system
        browser). Blocks until done, ``cancelled()`` turns true, or ``timeout``
        seconds pass, so it runs on a worker thread. Returns whether plan usage was
        granted; raises :class:`PlanError` on a failed or refused sign-in.

        OpenAI warns that the one-time code can fail just after the app is
        registered. When the exchange says ``invalid_grant``, the sign-in starts
        once more with the client ID just issued, so the app is not registered a
        second time and the browser goes straight back."""
        retry_client = None
        for attempt in (1, 2):
            q, redirect_uri, verifier, nonce, sent = self._authorize(
                open_browser, cancelled, timeout, port, retry_client)
            back = q.get("client_id")
            if sent != FIRST_CLIENT and back and back != sent:
                raise PlanError("OpenAI answered for a different registration of "
                                "XSLOPE Studio than this sign-in asked for. Try "
                                "signing in again.")
            issued = back or (sent if sent != FIRST_CLIENT else "")
            if not q.get("code") or not issued or issued == FIRST_CLIENT:
                raise PlanError("OpenAI did not finish registering XSLOPE Studio. "
                                "Try signing in again.")
            r, body = self._exchange(q["code"], issued, verifier, redirect_uri,
                                     token_url)
            if r.status_code == 200:
                self._s.setValue("ai/chatgpt/client_id", issued)
                return self._keep(body, nonce=nonce)
            if attempt == 1 and _oauth_code(body) == "invalid_grant":
                retry_client = issued
                _debug("retry", client=issued)
                continue
            raise PlanError(_exchange_refusal(r, body, q.get("scope")),
                            code=_oauth_code(body), status=r.status_code)

    def _authorize(self, open_browser, cancelled, timeout, port, client):
        """One trip through the browser: returns the redirect's query, the
        redirect URI, the PKCE verifier, the nonce and the client ID sent."""
        verifier = _b64url(secrets.token_bytes(48))
        challenge = _b64url(hashlib.sha256(verifier.encode("ascii")).digest())
        state = _b64url(secrets.token_bytes(24))
        nonce = _b64url(secrets.token_bytes(24))
        box = {}
        done = threading.Event()

        class Handler(BaseHTTPRequestHandler):
            # A browser may open a connection and send nothing on it (Chrome
            # connects ahead of time); drop such a connection after a while
            # rather than keep its thread waiting.
            timeout = 15

            def log_message(self, *args):        # quiet: no console noise
                pass

            def do_GET(self):
                url = urllib.parse.urlparse(self.path)
                if url.path != CALLBACK_PATH:
                    self.send_response(404)
                    self.end_headers()
                    return
                q = {k: v[0] for k, v in urllib.parse.parse_qs(url.query).items()}
                _debug("callback", keys=sorted(q), client=q.get("client_id"),
                       scope=q.get("scope"), state_ok=q.get("state") == state,
                       code_len=len(q.get("code") or ""),
                       code_chars="".join(sorted({c for c in (q.get("code") or "")
                                                  if not c.isalnum()})),
                       error=q.get("error"), error_description=q.get("error_description"))
                if "query" in box:               # a repeat of the same redirect
                    return self._page(box["ok"])
                box["query"] = q
                box["ok"] = "code" in q and q.get("state") == state
                self._page(box["ok"])
                done.set()

            def _page(self, ok):
                self.send_response(200)
                self.send_header("Content-Type", "text/html; charset=utf-8")
                self.end_headers()
                self.wfile.write(_CALLBACK_PAGE.format(
                    title=("Signed in" if ok else "Sign-in did not finish"),
                    text=("You can close this tab and return to XSLOPE Studio."
                          if ok else "Return to XSLOPE Studio and try again."))
                    .encode("utf-8"))

        server = _listen_with(Handler, port)
        redirect_uri = f"http://127.0.0.1:{server.server_address[1]}{CALLBACK_PATH}"
        thread = threading.Thread(target=server.serve_forever, daemon=True,
                                  name="chatgpt-sign-in")
        thread.start()
        url = self.authorize_url(redirect_uri, state, nonce, challenge, client=client)
        sent = dict(urllib.parse.parse_qsl(urllib.parse.urlparse(url).query))["client_id"]
        _debug("authorize", client=sent, redirect_uri=redirect_uri)
        try:
            open_browser(url)
            start = time.time()
            while not done.wait(0.2):
                if cancelled():
                    raise PlanError("Sign-in cancelled.", code="cancelled")
                if time.time() - start > timeout:
                    raise PlanError("Sign-in timed out: the browser did not return.",
                                    code="timeout")
        finally:
            server.shutdown()
            server.server_close()
        q = box.get("query") or {}
        if q.get("error"):
            raise PlanError("OpenAI did not complete the sign-in: "
                            + (q.get("error_description") or q["error"]),
                            code=q.get("error"))
        if q.get("state") != state:
            raise PlanError("The sign-in did not match this request (state).")
        return q, redirect_uri, verifier, nonce, sent

    def _exchange(self, code, client, verifier, redirect_uri, token_url=None):
        """Trade the one-time code for tokens: returns (response, JSON body)."""
        httpx = _http()
        try:
            r = httpx.post(token_url or TOKEN_URL, data={
                "grant_type": "authorization_code", "client_id": client,
                "code": code, "code_verifier": verifier,
                "redirect_uri": redirect_uri, "resource": RESOURCE}, timeout=30)
        except Exception as exc:
            raise PlanError(f"Could not reach OpenAI to finish signing in "
                            f"({exc.__class__.__name__}).") from exc
        body = _json(r)
        hdrs = getattr(r, "headers", {}) or {}
        _debug("exchange", status=r.status_code, client=client,
               body=(None if r.status_code == 200 else body),
               request_id=hdrs.get("x-request-id") or hdrs.get("openai-request-id"))
        return r, body

    def sign_out(self, revoke_url=None):
        """Revoke the grant at OpenAI and forget it here. Returns whether OpenAI
        confirmed the revocation (the local copy is dropped either way)."""
        refresh, client = self._refresh_token(), self.client_id()
        confirmed = False
        if refresh and client:
            try:
                r = _http().post(revoke_url or REVOKE_URL, data={
                    "token": refresh, "token_type_hint": "refresh_token",
                    "client_id": client}, timeout=15)
                confirmed = r.status_code == 200
            except Exception:
                confirmed = False
        self._forget()
        return confirmed


#: The longest piece of a token kept in one keychain entry. Windows Credential
#: Manager holds at most 2,560 bytes of UTF-16 in one credential (1,280
#: characters); a longer token is kept as numbered pieces under the same name, so
#: it stays in the keychain on every system rather than falling back to settings.
_CHUNK = 1000


def _keyring_set(kr, token):
    service = _keyring_service()
    if len(token) <= _CHUNK:
        kr.set_password(service, _KEYRING_REFRESH, token)
        return
    pieces = [token[i:i + _CHUNK] for i in range(0, len(token), _CHUNK)]
    for i, piece in enumerate(pieces):
        kr.set_password(service, f"{_KEYRING_REFRESH}.{i}", piece)
    kr.set_password(service, _KEYRING_REFRESH, f"pieces:{len(pieces)}")


def _keyring_get(kr):
    service = _keyring_service()
    head = kr.get_password(service, _KEYRING_REFRESH)
    if head and head.startswith("pieces:"):
        n = int(head.split(":", 1)[1])
        parts = [kr.get_password(service, f"{_KEYRING_REFRESH}.{i}") for i in range(n)]
        if any(p is None for p in parts):
            return None
        return "".join(parts)
    return head


def _keyring_delete(kr):
    """Remove the token and any pieces of it (a missing entry is not an error)."""
    service = _keyring_service()
    try:
        head = kr.get_password(service, _KEYRING_REFRESH)
    except Exception:
        head = None
    names = [_KEYRING_REFRESH]
    if head and head.startswith("pieces:"):
        try:
            names += [f"{_KEYRING_REFRESH}.{i}" for i in range(int(head.split(":", 1)[1]))]
        except ValueError:
            pass
    for name in names:
        try:
            kr.delete_password(service, name)
        except Exception:
            pass


def _keyring_service():
    from .config import KEYRING_SERVICE
    return KEYRING_SERVICE


def _listen(port=None):
    """A loopback HTTP server on 127.0.0.1: the preferred port when free, else any.

    Each connection gets its own thread, so a browser connection that never sends
    a request (Chrome opens them ahead of time) cannot hold up the redirect that
    finishes the sign-in, or the shutdown when the user cancels."""
    for p in ([port] if port is not None else [PREFERRED_PORT, 0]):
        try:
            server = ThreadingHTTPServer(("127.0.0.1", p), BaseHTTPRequestHandler)
            server.daemon_threads = True
            return server
        except OSError:
            continue
    raise PlanError("Could not open a local port for the sign-in.")


def _json(response):
    try:
        return response.json()
    except Exception:
        return {}


_CALLBACK_PAGE = """<!doctype html><html><head><meta charset="utf-8">
<title>XSLOPE Studio: {title}</title>
<style>body{{font-family:-apple-system,Segoe UI,sans-serif;margin:4em auto;
max-width:30em;color:#222}}h1{{font-size:1.4em}}</style></head>
<body><h1>{title}</h1><p>{text}</p></body></html>"""


def _listen_with(handler, port=None):
    """:func:`_listen`, serving ``handler`` (sign_in's own, which knows the
    request's state)."""
    server = _listen(port)
    server.RequestHandlerClass = handler
    return server


# --- the model list ---------------------------------------------------------------
def list_plan_models(token, url=None, timeout=15):
    """The model slugs the signed-in account may use, in the order OpenAI lists
    them (only those it marks for listing). Raises on failure."""
    httpx = _http()
    r = httpx.get(url or MODELS_URL, headers={"Authorization": f"Bearer {token}",
                                              "Accept": "application/json"},
                  timeout=timeout)
    if r.status_code != 200:
        raise PlanError(f"OpenAI did not list the plan's models (HTTP "
                        f"{r.status_code}).", status=r.status_code)
    return parse_plan_models(_json(r))


def parse_plan_models(payload):
    """Slugs from the plan route's list: ``models[]`` rows with ``visibility`` of
    ``"list"``. Tolerates the general API's ``data[].id`` shape too. Never raises."""
    out = []
    if not isinstance(payload, dict):
        return out
    rows = payload.get("models")
    if isinstance(rows, list):
        for row in rows:
            if not isinstance(row, dict):
                continue
            if row.get("visibility", "list") != "list":
                continue
            slug = row.get("slug") or row.get("id")
            if isinstance(slug, str) and slug.strip() and slug.strip() not in out:
                out.append(slug.strip())
        return out
    rows = payload.get("data")
    if isinstance(rows, list):
        for row in rows:
            slug = row.get("id") if isinstance(row, dict) else None
            if isinstance(slug, str) and slug.strip() and slug.strip() not in out:
                out.append(slug.strip())
    return out


# --- the request ------------------------------------------------------------------
#: The namespace the assistant's function tools are grouped in on this route.
TOOL_NAMESPACE = "xslope"


def to_responses_input(messages):
    """OpenAI chat-format messages -> (instructions, Responses ``input`` items).

    The system message becomes ``instructions`` (the route rejects a system-role
    input item); user text and ``image_url`` parts become ``input_text`` and
    ``input_image``; an assistant message becomes an output-text message and one
    ``function_call`` item per tool call; a tool result becomes a
    ``function_call_output``."""
    instructions = []
    items = []
    for m in messages:
        role = m.get("role")
        content = m.get("content")
        if role == "system":
            instructions.append(_plain_text(content))
            continue
        if role == "user":
            parts = []
            if isinstance(content, str):
                parts.append({"type": "input_text", "text": content})
            elif isinstance(content, list):
                for part in content:
                    if not isinstance(part, dict):
                        continue
                    kind = part.get("type")
                    if kind == "text":
                        parts.append({"type": "input_text", "text": part.get("text", "")})
                    elif kind == "image_url":
                        url = part.get("image_url")
                        url = url.get("url") if isinstance(url, dict) else url
                        if url:
                            parts.append({"type": "input_image", "image_url": url})
            if parts:
                items.append({"type": "message", "role": "user", "content": parts})
            continue
        if role == "assistant":
            text = _plain_text(content)
            if text:
                items.append({"type": "message", "role": "assistant",
                              "content": [{"type": "output_text", "text": text}]})
            for tc in m.get("tool_calls") or []:
                fn = tc.get("function") or {}
                call = {"type": "function_call", "call_id": tc.get("id"),
                        "name": fn.get("name"), "arguments": fn.get("arguments") or "{}"}
                if tc.get("namespace"):
                    call["namespace"] = tc["namespace"]
                items.append(call)
            continue
        if role == "tool":
            items.append({"type": "function_call_output",
                          "call_id": m.get("tool_call_id"),
                          "output": _plain_text(content)})
    return "\n\n".join(t for t in instructions if t), items


def _plain_text(content):
    if isinstance(content, str):
        return content
    if isinstance(content, list):
        return "\n".join(p.get("text", "") for p in content
                         if isinstance(p, dict) and p.get("type") == "text")
    return "" if content is None else str(content)


def to_responses_tools(tools, form="namespace"):
    """Chat-format function tools -> the plan route's tools: grouped in one
    namespace (``form="namespace"``, OpenAI's documented form for this route) or
    as plain top-level function tools (``form="plain"``)."""
    funcs = []
    for t in tools or []:
        fn = (t or {}).get("function") or {}
        if not fn.get("name"):
            continue
        funcs.append({"type": "function", "name": fn["name"],
                      "description": fn.get("description", ""),
                      "parameters": fn.get("parameters") or {"type": "object",
                                                             "properties": {}}})
    if not funcs:
        return []
    if form == "plain":
        return funcs
    return [{"type": "namespace", "name": TOOL_NAMESPACE,
             "description": "XSLOPE Studio tools.", "tools": funcs}]


def request_body(model, messages, tools, form="namespace"):
    """The Responses request for one completion. With the tools in a namespace,
    an earlier call to one of them is replayed with that namespace too."""
    instructions, items = to_responses_input(messages)
    if form == "namespace":
        names = {((t or {}).get("function") or {}).get("name") for t in tools or []}
        for item in items:
            if item.get("type") == "function_call" and item.get("name") in names:
                item.setdefault("namespace", TOOL_NAMESPACE)
    body = {"model": model, "input": items, "store": False, "stream": True}
    if instructions:
        body["instructions"] = instructions
    rt = to_responses_tools(tools, form)
    if rt:
        body["tools"] = rt
    return body


def _error_from(payload, status=None):
    err = payload.get("error") if isinstance(payload, dict) else None
    if isinstance(err, dict):
        return PlanError(str(err.get("message") or err.get("code") or "error"),
                         code=err.get("code"), status=status)
    if isinstance(payload, dict) and payload.get("detail"):
        return PlanError(str(payload["detail"]), status=status)
    return PlanError(f"OpenAI answered HTTP {status}.", status=status)


def read_stream(lines):
    """The final response object out of a Responses event stream (an iterable of
    text lines). Function calls and messages are collected from
    ``response.output_item.done`` too, in case the completed event carries no
    output. Raises :class:`PlanError` on ``response.failed`` or ``error``."""
    items, final, event, data = [], None, None, []

    def flush():
        nonlocal final
        if not data:
            return
        raw = "\n".join(data)
        data.clear()
        if raw.strip() == "[DONE]":
            return
        try:
            obj = json.loads(raw)
        except Exception:
            return
        kind = obj.get("type") or event
        if kind == "response.output_item.done" and isinstance(obj.get("item"), dict):
            items.append(obj["item"])
        elif kind == "response.completed":
            final = obj.get("response") or {}
        elif kind in ("response.failed", "response.incomplete"):
            resp = obj.get("response") or {}
            raise _error_from(resp if resp.get("error") else obj)
        elif kind == "error":
            raise _error_from({"error": obj.get("error") or obj})

    for line in lines:
        line = line.rstrip("\r\n") if isinstance(line, str) else line
        if line == "":
            flush()
            event = None
            continue
        if line.startswith(":"):
            continue
        if line.startswith("event:"):
            event = line[6:].strip()
        elif line.startswith("data:"):
            data.append(line[5:].lstrip())
    flush()
    if final is None:
        raise PlanError("The reply ended before it was complete.")
    if not final.get("output"):
        final = dict(final, output=items)
    return final


def to_chat_reply(response):
    """A completed Responses object -> a litellm-shaped reply."""
    texts, calls = [], []
    for item in response.get("output") or []:
        kind = item.get("type")
        if kind == "message":
            for part in item.get("content") or []:
                if part.get("type") in ("output_text", "text") and part.get("text"):
                    texts.append(part["text"])
        elif kind == "function_call":
            calls.append(types.SimpleNamespace(
                id=item.get("call_id") or item.get("id"), type="function",
                namespace=item.get("namespace"),
                function=types.SimpleNamespace(name=item.get("name"),
                                               arguments=item.get("arguments") or "{}")))
    message = types.SimpleNamespace(content="\n\n".join(texts) if texts else None,
                                    tool_calls=calls or None)
    u = response.get("usage") or {}
    cached = ((u.get("input_tokens_details") or {}).get("cached_tokens")
              if isinstance(u.get("input_tokens_details"), dict) else 0) or 0
    usage = types.SimpleNamespace(
        prompt_tokens=int(u.get("input_tokens") or 0),
        completion_tokens=int(u.get("output_tokens") or 0),
        prompt_tokens_details=types.SimpleNamespace(cached_tokens=int(cached)))
    return types.SimpleNamespace(
        choices=[types.SimpleNamespace(message=message)], usage=usage)


def completion(messages, tools=None, model=None, plan=None, url=None, form=None,
               timeout=600, **_ignored):
    """``litellm.completion`` for the ChatGPT plan route (see the module note).

    Parameters the route does not take (``max_tokens``, ``temperature``) arrive in
    ``_ignored`` and are dropped."""
    plan = plan or ChatGPTPlan()
    token = plan.access_token()
    form = form or tool_form()
    body = request_body(model, messages, tools, form)
    httpx = _http()
    with httpx.stream("POST", url or RESPONSES_URL, json=body, timeout=timeout,
                      headers={"Authorization": f"Bearer {token}",
                               "Accept": "text/event-stream"}) as r:
        if r.status_code != 200:
            r.read()
            err = _error_from(_json(r), status=r.status_code)
            if r.status_code == 401:
                raise SignInNeeded(str(err), code=err.code, status=401)
            raise err
        final = read_stream(r.iter_lines())
    return to_chat_reply(final)


def tool_form():
    """How function tools are sent on this route: ``"namespace"`` (OpenAI's
    documented form). An environment override exists for diagnosing the route."""
    return os.environ.get("XSLOPE_CHATGPT_TOOL_FORM", "namespace")


def friendly_error(exc):
    """The assistant's one-line explanation of a plan-route error, or None."""
    code = getattr(exc, "code", None)
    if isinstance(exc, SignInNeeded) or code == "subscription_sharing_invalid_user":
        return ("Your ChatGPT sign-in has ended. Sign in with ChatGPT again in the "
                "assistant's Settings.")
    if code == "subscription_sharing_usage_limit_exceeded":
        return ("You have reached your ChatGPT plan's usage limit for now. Manage "
                f"usage in your ChatGPT settings: {USAGE_URL}")
    if code == "subscription_sharing_user_not_eligible":
        return ("Your ChatGPT plan can't be used in other apps (the plan, the "
                "workspace, or its policy doesn't allow it). Use an API key instead, "
                "in the assistant's Settings.")
    if code in ("subscription_sharing_usage_unavailable",
                "subscription_sharing_user_unavailable"):
        return "ChatGPT plan usage is unavailable for a moment. Try again shortly."
    if code == "subscription_sharing_unsupported_capability":
        return (f"The ChatGPT plan route doesn't support part of this request "
                f"({exc}).")
    if isinstance(exc, PlanError):
        return f"ChatGPT plan: {exc}"
    return None
