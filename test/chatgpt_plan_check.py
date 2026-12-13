"""Checks on the ChatGPT plan route of the Studio assistant (studio/ai/chatgpt_plan.py).

Everything runs against a stand-in for OpenAI's sign-in and Responses servers on
127.0.0.1, with the settings in a scratch file and no keychain, so no real account,
token or network is touched. What is guarded:

  A. SIGN-IN. The browser URL carries every parameter OpenAI's open-source flow
     names (the first-registration client, the app's name, the install's host ID,
     PKCE S256, state, nonce, the scope with plan usage, the API resource, a
     127.0.0.1 loopback redirect); the redirect's code and issued client ID are
     exchanged for tokens; the account and the plan grant are kept. A second
     sign-in uses the issued client and no name hint. A redirect with the wrong
     state is refused. A browser connection that sends nothing (Chrome connects
     ahead of time) does not hold up the redirect that follows it. A code that
     OpenAI turns down (invalid_grant) right after registering the app starts one
     more trip with the issued client ID (no second registration); a second
     refusal is reported. The opt-in diagnostic log records the steps but never
     a code or a token.
  B. TOKENS. A stale access token is renewed with the refresh token, which is
     replaced by the rotated one; an ended grant (invalid_grant) clears the sign-in
     and asks for a new one; sign-out revokes the refresh token and forgets it.
  C. THE REQUEST. The chat-format history becomes the Responses request: the system
     prompt as instructions, text and pictures as input_text and input_image, the
     tool in a namespace, earlier calls and results as function_call (with the
     namespace) and function_call_output, store false and stream true, and no
     max_tokens or temperature.
  D. THE REPLY. A streamed reply's text, function call and token counts come back
     in the shape the agent loop reads; a usage-limit error, refused before the
     stream or failed in it, comes back as the plan's own error with a sentence
     that links to ChatGPT's usage settings.
  E. WIRING. The provider is ready only when signed in; the agent loop calls the
     plan route for it; the model list reads the plan's own list; the Settings
     dialog swaps the key field for the sign-in row and says who is signed in.
  F. KEYCHAIN. A sign-in pass longer than Windows Credential Manager holds in one
     entry (1,280 characters) is kept as pieces and read back whole; a shorter
     one replacing it leaves no pieces behind; sign-out removes them all.
"""

from __future__ import annotations

import json
import os
import shutil
import socket
import sys
import tempfile
import threading
import time
import urllib.parse
import urllib.request
from http.server import BaseHTTPRequestHandler, HTTPServer

_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _REPO)
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

FAILURES = []


def check(name, cond, detail=""):
    tag = "PASS" if cond else "FAIL"
    print(f"  [{tag}] {name}" + (f"  — {detail}" if detail else ""))
    if not cond:
        FAILURES.append(name)


def _b64(obj):
    import base64
    raw = json.dumps(obj).encode()
    return base64.urlsafe_b64encode(raw).rstrip(b"=").decode()


def _jwt(claims):
    return f"{_b64({'alg': 'none'})}.{_b64(claims)}.sig"


class FakeOpenAI:
    """Token, revoke, models and responses endpoints, recording what they got."""

    def __init__(self):
        self.requests = []
        self.refresh_count = 0
        self.nonce = None
        self.refresh_error = None
        self.code_errors = []              # errors for the next code exchanges
        self.responses_reply = None        # (status, headers, body-bytes)
        outer = self

        class H(BaseHTTPRequestHandler):
            def log_message(self, *a):
                pass

            def _form(self):
                n = int(self.headers.get("Content-Length") or 0)
                raw = self.rfile.read(n).decode()
                return raw

            def _send(self, status, obj, ctype="application/json"):
                body = obj if isinstance(obj, bytes) else json.dumps(obj).encode()
                self.send_response(status)
                self.send_header("Content-Type", ctype)
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                self.wfile.write(body)

            def do_GET(self):
                outer.requests.append(("GET", self.path, dict(self.headers), ""))
                if self.path.startswith("/models"):
                    self._send(200, {"models": [
                        {"slug": "gpt-6.2-sol", "display_name": "GPT-6.2 Sol",
                         "visibility": "list"},
                        {"slug": "gpt-hidden", "display_name": "Hidden",
                         "visibility": "hide"},
                        {"slug": "gpt-6.1-sol", "display_name": "GPT-6.1 Sol",
                         "visibility": "list"}]})
                else:
                    self._send(404, {})

            def do_POST(self):
                raw = self._form()
                outer.requests.append(("POST", self.path, dict(self.headers), raw))
                if self.path.startswith("/token"):
                    f = dict(urllib.parse.parse_qsl(raw))
                    if f.get("grant_type") == "authorization_code" and outer.code_errors:
                        self._send(400, {"error": outer.code_errors.pop(0)})
                    elif f.get("grant_type") == "authorization_code":
                        self._send(200, {
                            "access_token": "at-1", "refresh_token": "rt-1",
                            "expires_in": 3600, "token_type": "Bearer",
                            "scope": "openid profile email offline_access "
                                     "resource.invoke chatgpt.tokens.use.direct",
                            "id_token": _jwt({"nonce": outer.nonce,
                                              "email": "engineer@example.com"})})
                    elif f.get("grant_type") == "refresh_token":
                        if outer.refresh_error:
                            self._send(400, {"error": outer.refresh_error})
                            return
                        outer.refresh_count += 1
                        n = outer.refresh_count + 1
                        self._send(200, {
                            "access_token": f"at-{n}", "refresh_token": f"rt-{n}",
                            "expires_in": 3600, "token_type": "Bearer",
                            "scope": "openid offline_access resource.invoke "
                                     "chatgpt.tokens.use.direct"})
                    else:
                        self._send(400, {"error": "unsupported_grant_type"})
                elif self.path.startswith("/revoke"):
                    self._send(200, b"", "text/plain")
                elif self.path.startswith("/responses"):
                    status, ctype, body = outer.responses_reply
                    self._send(status, body, ctype)
                else:
                    self._send(404, {})

        self.server = HTTPServer(("127.0.0.1", 0), H)
        self.base = f"http://127.0.0.1:{self.server.server_address[1]}"
        threading.Thread(target=self.server.serve_forever, daemon=True).start()

    def last(self, path):
        for r in reversed(self.requests):
            if r[1].startswith(path):
                return r
        return None


def _sse(events):
    out = []
    for e in events:
        out.append(f"event: {e['type']}\ndata: {json.dumps(e)}\n\n")
    return "".join(out).encode()


def run():
    from PySide6.QtCore import QSettings
    from PySide6.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    import studio.ai.chatgpt_plan as cp
    tmp = tempfile.mkdtemp()
    fake = FakeOpenAI()
    saved = {k: getattr(cp, k) for k in ("TOKEN_URL", "REVOKE_URL", "RESPONSES_URL",
                                         "MODELS_URL", "_keyring")}
    cp.TOKEN_URL = fake.base + "/token"
    cp.REVOKE_URL = fake.base + "/revoke"
    cp.RESPONSES_URL = fake.base + "/responses"
    cp.MODELS_URL = fake.base + "/models"
    cp._keyring = lambda: None                    # settings only: never the keychain
    settings = QSettings(os.path.join(tmp, "plan.ini"), QSettings.IniFormat)
    try:
        _check_sign_in(cp, fake, settings)
        _check_tokens(cp, fake, settings)
        _check_request(cp)
        _check_reply(cp, fake, settings)
        _check_wiring(cp, fake, settings, app)
        _check_keychain(cp, settings)
    finally:
        for k, v in saved.items():
            setattr(cp, k, v)
        cp._ACCESS.update(token=None, expires=0.0)
        fake.server.shutdown()
        shutil.rmtree(tmp, ignore_errors=True)
    return list(FAILURES)


def _browser_for(fake, captured, client_id="oaiapp_test", tamper=False, idle=None):
    """An 'open the browser' that plays OpenAI: reads the URL, then sends the
    loopback redirect a signed-in user's browser would."""
    def open_browser(url):
        q = dict(urllib.parse.parse_qsl(urllib.parse.urlparse(url).query))
        captured.append((url, q))
        fake.nonce = q.get("nonce")

        def redirect():
            time.sleep(0.2)
            if idle is not None:          # a connection that never sends a request
                port = urllib.parse.urlparse(q["redirect_uri"]).port
                idle.append(socket.create_connection(("127.0.0.1", port), timeout=5))
                time.sleep(0.3)
            back = {"code": "code-123", "state": q["state"] + ("x" if tamper else ""),
                    "scope": "chatgpt.tokens.use.direct openid", "client_id": client_id}
            urllib.request.urlopen(q["redirect_uri"] + "?" + urllib.parse.urlencode(back),
                                   timeout=5).read()
        threading.Thread(target=redirect, daemon=True).start()
    return open_browser


def _check_sign_in(cp, fake, settings):
    plan = cp.ChatGPTPlan(settings)
    captured = []
    granted = plan.sign_in(_browser_for(fake, captured), timeout=20)
    url, q = captured[0]
    check("A: the sign-in opens OpenAI's authorize page",
          url.startswith("https://auth.openai.com/api/accounts/authorize?"), url[:60])
    want = {"client_id": "dynamic_agent_client", "agent_name_hint": "XSLOPE Studio",
            "response_type": "code", "resource": "https://api.openai.com/v1",
            "code_challenge_method": "S256",
            "scope": "openid profile email offline_access resource.invoke "
                     "chatgpt.tokens.use.direct"}
    check("A: a first sign-in registers the app by name, with plan usage in the scope",
          all(q.get(k) == v for k, v in want.items()),
          repr({k: q.get(k) for k in want}))
    check("A: the install's host ID, PKCE, state and nonce are sent; the redirect is "
          "a 127.0.0.1 loopback",
          q.get("ext_agent_host_id", "").startswith("urn:uuid:")
          and len(q.get("code_challenge", "")) >= 43 and q.get("state") and q.get("nonce")
          and q.get("redirect_uri", "").startswith("http://127.0.0.1:")
          and q["redirect_uri"].endswith("/auth/callback"), repr(q.get("redirect_uri")))
    tok = fake.last("/token")
    f = dict(urllib.parse.parse_qsl(tok[3]))
    check("A: the code is exchanged with the issued client, the PKCE verifier, the "
          "same redirect and the resource",
          f.get("grant_type") == "authorization_code" and f.get("client_id") == "oaiapp_test"
          and f.get("code") == "code-123" and len(f.get("code_verifier", "")) >= 43
          and f.get("redirect_uri") == q["redirect_uri"]
          and f.get("resource") == "https://api.openai.com/v1", repr(f))
    check("A: the sign-in is kept: issued client, account, plan granted",
          granted and plan.signed_in() and plan.client_id() == "oaiapp_test"
          and plan.account() == "engineer@example.com" and plan.plan_enabled(),
          f"{granted} {plan.client_id()} {plan.account()}")
    host = plan.host_id()
    captured2 = []
    plan.sign_in(_browser_for(fake, captured2), timeout=20)
    q2 = captured2[0][1]
    check("A: a later sign-in uses the issued client, the same host ID, no name hint",
          q2.get("client_id") == "oaiapp_test" and "agent_name_hint" not in q2
          and q2.get("ext_agent_host_id") == host, repr(q2.get("client_id")))
    captured3 = []
    try:
        plan.sign_in(_browser_for(fake, captured3, tamper=True), timeout=20)
        refused = False
    except cp.PlanError:
        refused = True
    check("A: a redirect whose state is not this sign-in's is refused", refused)
    idle = []
    t0 = time.time()
    try:
        ok = plan.sign_in(_browser_for(fake, [], idle=idle), timeout=8)
    except cp.PlanError as exc:
        ok = f"refused: {exc}"
    finally:
        for sock in idle:
            sock.close()
    check("A: an idle browser connection does not hold up the redirect after it",
          ok is True and idle and time.time() - t0 < 5,
          f"{ok!r}, {time.time() - t0:.1f} s")
    _check_code_retry(cp, fake, settings)


def _check_code_retry(cp, fake, settings):
    log = os.path.join(tempfile.mkdtemp(), "plan_debug.jsonl")
    os.environ["XSLOPE_CHATGPT_DEBUG"] = log
    try:
        settings.remove("ai/chatgpt/client_id")          # a first sign-in again
        plan = cp.ChatGPTPlan(settings)
        fake.code_errors = ["invalid_grant"]
        trips = []
        ok = plan.sign_in(_browser_for(fake, trips, client_id="oaiapp_new"), timeout=20)
        qs = [q for _, q in trips]
        check("A: a code turned down after registering starts one more trip with the "
              "issued client and no name hint, and then signs in",
              ok is True and len(qs) == 2 and qs[0].get("client_id") == "dynamic_agent_client"
              and qs[1].get("client_id") == "oaiapp_new" and "agent_name_hint" not in qs[1]
              and plan.client_id() == "oaiapp_new",
              f"{ok!r}, trips {[q.get('client_id') for q in qs]}")
        settings.remove("ai/chatgpt/client_id")
        fake.code_errors = ["invalid_grant", "invalid_grant"]
        trips = []
        try:
            plan.sign_in(_browser_for(fake, trips, client_id="oaiapp_new"), timeout=20)
            msg = None
        except cp.PlanError as exc:
            msg = str(exc)
        check("A: a second refusal is reported after two trips, not retried again",
              msg is not None and "invalid_grant" in msg and len(trips) == 2,
              f"{msg!r}, {len(trips)} trips")
        text = open(log, encoding="utf-8").read()
        events = [json.loads(line)["event"] for line in text.splitlines()]
        check("A: the diagnostic log records the steps but no code or token",
              {"authorize", "callback", "exchange", "retry"} <= set(events)
              and "code-123" not in text and "at-1" not in text and "rt-1" not in text,
              repr(events[:6]))
    finally:
        os.environ.pop("XSLOPE_CHATGPT_DEBUG", None)
        fake.code_errors = []
        settings.setValue("ai/chatgpt/client_id", "oaiapp_test")
        shutil.rmtree(os.path.dirname(log), ignore_errors=True)


def _check_tokens(cp, fake, settings):
    plan = cp.ChatGPTPlan(settings)
    cp._ACCESS.update(token=None, expires=0.0)          # stale
    before = plan._refresh_token()
    tok = plan.access_token()
    r = dict(urllib.parse.parse_qsl(fake.last("/token")[3]))
    check("B: a stale access token is renewed with the refresh token, which rotates",
          tok.startswith("at-") and r.get("grant_type") == "refresh_token"
          and r.get("refresh_token") == before and plan._refresh_token() != before
          and r.get("resource") == "https://api.openai.com/v1",
          f"{tok} {before} -> {plan._refresh_token()}")
    n = fake.refresh_count
    plan.access_token()
    check("B: a fresh token is reused, not renewed again", fake.refresh_count == n)
    cp._ACCESS.update(token=None, expires=0.0)
    fake.refresh_error = "invalid_grant"
    try:
        plan.access_token()
        ended = False
    except cp.SignInNeeded:
        ended = True
    fake.refresh_error = None
    check("B: an ended grant clears the sign-in and asks for a new one",
          ended and not plan.signed_in() and plan.client_id() == "oaiapp_test")
    # Signed in again (the issued client is reused), then signed out.
    plan.sign_in(_browser_for(fake, []), timeout=20)
    rt = plan._refresh_token()
    confirmed = plan.sign_out()
    rv = dict(urllib.parse.parse_qsl(fake.last("/revoke")[3]))
    check("B: sign-out revokes the refresh token at OpenAI and forgets it here",
          confirmed and rv.get("token") == rt and rv.get("token_type_hint") == "refresh_token"
          and rv.get("client_id") == "oaiapp_test" and not plan.signed_in(), repr(rv))


def _history():
    return [
        {"role": "system", "content": "You are the assistant."},
        {"role": "user", "content": [
            {"type": "text", "text": "Build this section."},
            {"type": "image_url", "image_url": {"url": "data:image/png;base64,AAAA"}}]},
        {"role": "assistant", "content": "Building it.", "tool_calls": [
            {"id": "call_1", "type": "function",
             "function": {"name": "run_python", "arguments": "{\"code\": \"x=1\"}"}}]},
        {"role": "tool", "tool_call_id": "call_1", "content": "ok"},
    ]


def _check_request(cp):
    from studio.ai.assistant import RUN_PYTHON_TOOL
    body = cp.request_body("gpt-6.2-sol", _history(), [RUN_PYTHON_TOOL])
    items = body["input"]
    check("C: the system prompt goes as instructions, never as an input item",
          body.get("instructions") == "You are the assistant."
          and all(i.get("role") != "system" for i in items))
    user = items[0]
    check("C: the user's text and picture are input_text and input_image",
          user["role"] == "user"
          and [p["type"] for p in user["content"]] == ["input_text", "input_image"]
          and user["content"][1]["image_url"].startswith("data:image/png"), repr(user))
    call = next(i for i in items if i.get("type") == "function_call")
    out = next(i for i in items if i.get("type") == "function_call_output")
    check("C: an earlier call and its result replay as function_call (with the tools' "
          "namespace) and function_call_output",
          call["call_id"] == "call_1" and call["name"] == "run_python"
          and call.get("namespace") == "xslope" and out["call_id"] == "call_1"
          and out["output"] == "ok", repr(call))
    tools = body.get("tools") or []
    check("C: the tool goes in a namespace, as OpenAI asks for this route",
          len(tools) == 1 and tools[0]["type"] == "namespace"
          and tools[0]["tools"][0]["name"] == "run_python"
          and tools[0]["tools"][0]["parameters"]["required"] == ["code"], repr(tools)[:120])
    check("C: store false and stream true, and nothing the route refuses",
          body["store"] is False and body["stream"] is True
          and not ({"max_tokens", "max_output_tokens", "temperature"} & set(body)))


def _check_reply(cp, fake, settings):
    from studio.ai.assistant import RUN_PYTHON_TOOL, _reply_message, usage_from_response
    plan = cp.ChatGPTPlan(settings)
    plan.sign_in(_browser_for(fake, []), timeout=20)
    msg_item = {"type": "message", "role": "assistant",
                "content": [{"type": "output_text", "text": "Running it."}]}
    call_item = {"type": "function_call", "call_id": "call_9", "name": "run_python",
                 "namespace": "xslope", "arguments": "{\"code\": \"print(1)\"}"}
    fake.responses_reply = (200, "text/event-stream", _sse([
        {"type": "response.created", "response": {"id": "r1"}},
        {"type": "response.output_item.done", "item": msg_item},
        {"type": "response.output_item.done", "item": call_item},
        {"type": "response.completed", "response": {
            "id": "r1", "output": [msg_item, call_item],
            "usage": {"input_tokens": 1200, "output_tokens": 80,
                      "input_tokens_details": {"cached_tokens": 1000}}}}]))
    resp = cp.completion(messages=_history(), tools=[RUN_PYTHON_TOOL],
                         model="gpt-6.2-sol", plan=plan, max_tokens=4096)
    sent = fake.last("/responses")
    sent_body = json.loads(sent[3])
    check("D: the request carries the sign-in's token and the model, without max_tokens",
          sent[2].get("Authorization", "").startswith("Bearer at-")
          and sent_body["model"] == "gpt-6.2-sol" and "max_tokens" not in sent_body)
    m = _reply_message(resp)
    tc = (m.tool_calls or [None])[0]
    check("D: the streamed reply comes back as text and a tool call the loop runs",
          m.content == "Running it." and tc is not None and tc.id == "call_9"
          and tc.function.name == "run_python"
          and json.loads(tc.function.arguments) == {"code": "print(1)"}, repr(m))
    u = usage_from_response(resp)
    check("D: token counts are read, cached input included",
          u == {"input": 1200, "cached_input": 1000, "output": 80}, repr(u))
    fake.responses_reply = (429, "application/json", {"error": {
        "code": "subscription_sharing_usage_limit_exceeded",
        "message": "Usage limit reached."}})
    try:
        cp.completion(messages=_history(), tools=[RUN_PYTHON_TOOL], model="gpt-6.2-sol",
                      plan=plan)
        err = None
    except cp.PlanError as exc:
        err = exc
    text = cp.friendly_error(err) if err else ""
    check("D: a usage limit refused up front is the plan's error, pointing to "
          "ChatGPT's usage settings",
          err is not None and err.code == "subscription_sharing_usage_limit_exceeded"
          and cp.USAGE_URL in text, text)
    fake.responses_reply = (200, "text/event-stream", _sse([
        {"type": "response.created", "response": {"id": "r2"}},
        {"type": "response.failed", "response": {"id": "r2", "error": {
            "code": "subscription_sharing_usage_limit_exceeded",
            "message": "Usage limit reached."}}}]))
    try:
        cp.completion(messages=_history(), tools=[RUN_PYTHON_TOOL], model="gpt-6.2-sol",
                      plan=plan)
        code = None
    except cp.PlanError as exc:
        code = exc.code
    check("D: a usage limit that arrives mid-stream is the same error",
          code == "subscription_sharing_usage_limit_exceeded", repr(code))


def _check_wiring(cp, fake, settings, app):
    from studio.ai.config import AssistantConfig
    from studio.ai import models as model_list
    cfg = AssistantConfig(settings)
    cfg.set_selection("chatgpt", "gpt-6.2-sol")
    plan = cp.ChatGPTPlan(settings)
    plan.sign_out()
    not_ready = cfg.is_ready()
    plan.sign_in(_browser_for(fake, []), timeout=20)
    kw = cfg.completion_kwargs()
    check("E: the plan provider is ready only when signed in, and routes to the plan",
          not not_ready and cfg.is_ready() and kw == {"model": "gpt-6.2-sol",
                                                       "plan_route": "chatgpt"}, repr(kw))
    payload = json.loads(urllib.request.urlopen(fake.base + "/models").read())
    check("E: the model list keeps the plan's listed models, in order",
          model_list.parse_models("chatgpt", payload) == ["gpt-6.2-sol", "gpt-6.1-sol"])
    # The agent loop calls the plan route for this provider.
    import studio.ai.assistant as asst
    seen = {}

    def fake_completion(**kw):
        seen.update(kw)
        return "reply"
    real = cp.completion
    cp.completion = fake_completion
    try:
        worker = asst._AgentWorker({"model": "gpt-6.2-sol", "plan_route": "chatgpt"},
                                   "sys", [], [])
        got = worker._completion(None, messages=[], tools=[], max_tokens=10,
                                 model="gpt-6.2-sol", plan_route="chatgpt")
    finally:
        cp.completion = real
    check("E: the agent loop calls the plan route, not litellm, for this provider",
          got == "reply" and seen.get("model") == "gpt-6.2-sol"
          and "plan_route" not in seen, repr(seen))
    from studio.ai.settings_dialog import AssistantSettingsDialog
    dlg = AssistantSettingsDialog(cfg, auto_refresh=False)
    form = dlg._form
    row_key = form.isRowVisible(dlg.api_key)
    row_sign = form.isRowVisible(dlg.signin_row)
    status = dlg.signin_status.text()
    check("E: the Settings dialog shows the sign-in row in place of the key, and who "
          "is signed in",
          not row_key and row_sign and "engineer@example.com" in status
          and dlg.signout_btn.isVisibleTo(dlg) and not dlg.signin_btn.isVisibleTo(dlg),
          status)
    dlg.provider.setCurrentIndex(dlg.provider.findData("anthropic"))
    check("E: another provider shows the key field again",
          form.isRowVisible(dlg.api_key) and not form.isRowVisible(dlg.signin_row))
    dlg.reject()


class _CredManager:
    """A keychain that refuses a secret longer than Windows Credential Manager
    takes in one entry."""

    LIMIT = 1280

    def __init__(self):
        self.store = {}

    def set_password(self, service, name, value):
        if len(value) > self.LIMIT:
            raise ValueError("credential too large")
        self.store[(service, name)] = value

    def get_password(self, service, name):
        return self.store.get((service, name))

    def delete_password(self, service, name):
        if (service, name) not in self.store:
            raise KeyError(name)
        del self.store[(service, name)]


def _check_keychain(cp, settings):
    kr = _CredManager()
    real = cp._keyring
    cp._keyring = lambda: kr
    try:
        plan = cp.ChatGPTPlan(settings)
        long_token = "r" * 1500 + "s" * 1500
        plan._store_refresh_token(long_token)
        whole = plan._refresh_token() == long_token
        sizes = [len(v) for v in kr.store.values()]
        in_settings = bool(settings.value("ai/chatgpt/refresh_fallback", ""))
        check("F: a pass longer than one Credential Manager entry is kept as pieces "
              "in the keychain and read back whole",
              whole and len(kr.store) > 1 and max(sizes) <= _CredManager.LIMIT
              and not in_settings, f"{len(kr.store)} entries, sizes {sizes}")
        plan._store_refresh_token("short-token")
        check("F: a shorter pass replacing it leaves no pieces behind",
              plan._refresh_token() == "short-token" and len(kr.store) == 1,
              repr(list(kr.store)))
        plan._store_refresh_token(long_token)
        plan._store_refresh_token("")
        check("F: signing out removes every piece", not kr.store, repr(list(kr.store)))
    finally:
        cp._keyring = real


def main():
    print("ChatGPT plan route of the Studio assistant:")
    run()
    if FAILURES:
        print(f"\n{len(FAILURES)} FAILURE(S):")
        for name in FAILURES:
            print(f"  - {name}")
        raise SystemExit(1)
    print("\nAll ChatGPT plan checks passed.")


if __name__ == "__main__":
    main()
