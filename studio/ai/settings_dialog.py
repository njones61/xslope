"""AssistantSettingsDialog — pick provider/model and store the API key.

Cross-platform: the key goes to the OS keychain via ``keyring`` (no environment
variables). Ollama needs no key (local, free) but exposes a base-URL field.

**The model box is built, not baked.** Opening the dialog (or switching provider,
or pressing Refresh) asks the selected provider for its own model list in the
background, falling back to the last list it saw and then to the list this
version shipped with; a curated manifest marks the recommended model and any
superseded ones. The box is editable throughout, so any model id can be typed —
including one published after this build. See :mod:`studio.ai.models`.
"""

from __future__ import annotations

from PySide6.QtCore import QThread, Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QDialog, QDialogButtonBox, QFormLayout, QHBoxLayout, QLayout,
    QLabel, QLineEdit, QMessageBox, QProgressDialog, QPushButton, QVBoxLayout, QWidget,
)

from . import models as model_list
from .config import PROVIDERS, model_is_vision


class _PlanThread(QThread):
    """Signs in with ChatGPT, or out, off the GUI thread: the sign-in waits on the
    browser, and both talk to OpenAI. ``done`` carries ``(ok, result)``: the
    sign-in's "plan usage granted" or the sign-out's "revocation confirmed", or
    the error."""

    done = Signal(object)

    def __init__(self, plan, action, parent=None):
        super().__init__(parent)
        self._plan = plan
        self._action = action
        self.cancelled = False

    def run(self):
        import webbrowser
        try:
            if self._action == "sign_in":
                result = self._plan.sign_in(webbrowser.open,
                                            cancelled=lambda: self.cancelled)
            else:
                result = self._plan.sign_out()
            self.done.emit((True, result))
        except Exception as exc:
            self.done.emit((False, exc))


class AssistantSettingsDialog(QDialog):
    def __init__(self, config, parent=None, auto_refresh=True):
        super().__init__(parent)
        self.setWindowTitle("Assistant settings")
        self._config = config
        self._auto_refresh = auto_refresh
        self._runner = None
        self._source = "static"
        self._listed = 0

        layout = QVBoxLayout(self)
        # The notes under the form are word-wrapped and change length with the
        # provider; the dialog must grow with them rather than squeeze the form
        # rows above (the Model row collapsed to a sliver on Kimi's longer note).
        layout.setSizeConstraint(QLayout.SetMinimumSize)
        # That constraint replaces the widget's own minimum with the layout's, so
        # the dialog's floor width rides in the layout itself; a setMinimumWidth
        # here is overwritten and the dialog opens narrow, wrapping every note.
        layout.addStrut(460)
        form = QFormLayout()
        # Let the field column grow to the dialog width (so the URL isn't clipped)
        # and give the rows breathing room.
        form.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        form.setHorizontalSpacing(10)
        form.setVerticalSpacing(10)

        self.provider = QComboBox()
        for key, spec in PROVIDERS.items():
            self.provider.addItem(spec["label"], key)
        idx = self.provider.findData(config.provider())
        if idx >= 0:
            self.provider.setCurrentIndex(idx)
        form.addRow("Provider", self.provider)

        # The model box is ALWAYS editable: enumeration can fail, and a model can
        # be a day old. Its item text carries the manifest's marking while the id
        # rides in the item data, so what gets saved is the id either way.
        self.model = QComboBox()
        self.model.setEditable(True)
        self.model.setInsertPolicy(QComboBox.NoInsert)
        self.model.setToolTip("Pick a model, or type any model id the provider "
                              "accepts.")
        self.refresh_btn = QPushButton("Refresh")
        self.refresh_btn.setObjectName("refresh_models")
        self.refresh_btn.setToolTip("Ask the provider for its current model list.")
        self.refresh_btn.clicked.connect(lambda: self._start_refresh(manual=True))
        model_row = QHBoxLayout()
        model_row.setContentsMargins(0, 0, 0, 0)
        model_row.addWidget(self.model, 1)
        model_row.addWidget(self.refresh_btn)
        form.addRow("Model", model_row)

        self.api_key = QLineEdit()
        self.api_key.setEchoMode(QLineEdit.Password)
        self.api_key.setPlaceholderText("sk-…")
        form.addRow("API key", self.api_key)

        self.base_edit = QLineEdit()
        self.base_edit.setPlaceholderText("API base URL")
        form.addRow("Base URL", self.base_edit)

        # The ChatGPT plan's credential is a sign-in, not a key: this row takes
        # the place of the two above for it.
        from .chatgpt_plan import ChatGPTPlan
        self._plan = ChatGPTPlan(getattr(config, "_s", None))
        self._plan_thread = None
        self.signin_row = QWidget()
        srow = QHBoxLayout(self.signin_row)
        srow.setContentsMargins(0, 0, 0, 0)
        self.signin_status = QLabel()
        self.signin_status.setObjectName("signin_status")
        self.signin_btn = QPushButton("Continue with ChatGPT")
        self.signin_btn.setObjectName("signin_button")
        self.signin_btn.clicked.connect(self._sign_in)
        self.signout_btn = QPushButton("Sign out")
        self.signout_btn.setObjectName("signout_button")
        self.signout_btn.clicked.connect(self._sign_out)
        srow.addWidget(self.signin_status, 1)
        srow.addWidget(self.signin_btn)
        srow.addWidget(self.signout_btn)
        form.addRow("ChatGPT", self.signin_row)
        self._form = form

        self.confirm = QCheckBox("Confirm before running code")
        self.confirm.setChecked(config.confirm_before_run())
        self.confirm.setToolTip("Show the code and ask before each run. Uncheck to "
                                "let the assistant run code automatically.")
        form.addRow("", self.confirm)

        layout.addLayout(form)
        # Where the model list came from (live / last known / shipped) and why.
        self.models_note = QLabel()
        self.models_note.setWordWrap(True)
        self.models_note.setObjectName("models_note")
        self.models_note.setStyleSheet("color:#666;")
        layout.addWidget(self.models_note)
        self.note = QLabel()
        self.note.setWordWrap(True)
        layout.addWidget(self.note)
        # Capability warning (shown only when the model can't / may not run code).
        self.caps_warn = QLabel()
        self.caps_warn.setWordWrap(True)
        self.caps_warn.setStyleSheet("color:#9a6700;")
        layout.addWidget(self.caps_warn)
        if not config.keyring_available():
            warn = QLabel("⚠ No system keychain found — the key will be stored in "
                          "app settings (less secure). Install 'keyring' for secure "
                          "storage.")
            warn.setWordWrap(True)
            layout.addWidget(warn)

        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self._save)
        bb.rejected.connect(self.reject)
        layout.addWidget(bb)

        self.provider.currentIndexChanged.connect(self._sync)
        self.model.currentTextChanged.connect(self._refresh_caps_note)  # vision is per-model
        self.model.currentTextChanged.connect(self._grow_to_fit)
        self._sync()

    # --- the model list --------------------------------------------------
    def _spec(self):
        return PROVIDERS[self.provider.currentData()]

    def _settings(self):
        return getattr(self._config, "_s", None)

    def current_model(self):
        """The model id the dialog would save — the selected row's id, or exactly
        what the user typed when it matches no row."""
        text = self.model.currentText().strip()
        idx = self.model.findText(text)
        if idx >= 0:
            data = self.model.itemData(idx)
            if data:
                return str(data)
        return text

    def _stored_model(self, provider):
        """This provider's remembered model, or — on a fresh install — the
        manifest's recommendation, falling back to the shipped list."""
        settings = self._settings()
        stored = settings.value(f"ai/model/{provider}", "") if settings else ""
        stored = str(stored or "").strip()
        return stored or model_list.default_model(provider, settings)

    def _populate(self, models, source, keep=""):
        """Fill the model box from ``models``, overlaid with the manifest."""
        manifest = model_list.load_manifest(self._settings())
        provider = self.provider.currentData()
        choices = model_list.model_choices(provider, models, manifest)
        self._source = source
        self._listed = len([m for m in (models or []) if str(m).strip()])
        self.model.blockSignals(True)
        self.model.clear()
        for choice in choices:
            self.model.addItem(choice.text, choice.id)
            if choice.note:
                self.model.setItemData(self.model.count() - 1, choice.note,
                                       Qt.ToolTipRole)
        wanted = (keep or self._stored_model(provider)).strip()
        idx = self.model.findData(wanted)
        if idx >= 0:
            self.model.setCurrentIndex(idx)
        else:
            self.model.setCurrentText(wanted)     # free text survives, always
        self.model.blockSignals(False)
        self._refresh_caps_note()

    def _sync(self):
        prov = self.provider.currentData()
        spec = self._spec()
        cached = model_list.load_cached(self._settings(), prov)
        models, source = model_list.resolve_models(prov, cached=cached)
        self._populate(models, source)

        needs_key = spec["needs_key"]
        self.api_key.setEnabled(needs_key)
        self.api_key.setText(self._config.api_key(prov) if needs_key else "")
        has_base = spec.get("base") is not None
        self.base_edit.setEnabled(has_base)
        self.base_edit.setText(self._config.base_url(prov) or "")
        signin = bool(spec.get("signin"))
        self._form.setRowVisible(self.api_key, not signin)
        self._form.setRowVisible(self.base_edit, not signin)
        self._form.setRowVisible(self.signin_row, signin)
        self._sync_signin()
        self._set_models_note()
        self._refresh_caps_note()
        if self._auto_refresh:
            self._start_refresh(manual=False)

    def _grow_to_fit(self):
        """Re-fit the dialog to its content after a note changes length. The
        notes are word-wrapped, so their height depends on the dialog width and
        Qt does not re-apply the minimum on its own; without this the form rows
        above are squeezed to make room."""
        lay = self.layout()
        lay.activate()
        width = max(self.width(), lay.totalMinimumSize().width())
        need = (lay.totalHeightForWidth(width) if lay.hasHeightForWidth()
                else lay.totalMinimumSize().height())
        if self.width() < width or self.height() < need:
            self.resize(width, max(self.height(), need))

    def _set_models_note(self, error=""):
        label = self._spec()["label"]
        if self._source == "live":
            # The source, never a count: a count tells the user nothing. Where
            # the box holds more than the provider listed, say where the rest
            # came from — the vision models a provider's list leaves out (Z.ai),
            # or the recommended models the recommendations add.
            text = f"Listed by {label}."
            if self.model.count() > self._listed:
                if self._spec().get("listing_incomplete"):
                    text = (f"Listed by {label}, plus its vision models, which "
                            f"its list leaves out.")
                else:
                    text = (f"Listed by {label}, plus the recommended models its "
                            f"list leaves out.")
        elif self._source == "cache":
            text = f"Last list seen from {label}."
        else:
            text = "Showing the models this version shipped with."
        if error:
            text += f" {error}"
        elif self._source != "live" and self._needs_key_first():
            text += (" Sign in to list your plan's models."
                     if self._spec().get("signin") else
                     " Enter the API key to list the current models.")
        if self._spec().get("vision_only"):
            # Say what the list leaves out, and why, right where the list is:
            # a user looking for a model this provider does have would otherwise
            # read the omission as a stale list.
            text += (f" Only the {label} models that can read an image are "
                     f"listed — the assistant is regularly shown a sketch or a "
                     f"photograph of a cross section.")
        self.models_note.setText(text + " Any model id can be typed in.")
        self._grow_to_fit()

    def _needs_key_first(self):
        if self._spec().get("signin"):
            return not self._plan.signed_in()
        return self._spec()["needs_key"] and not self.api_key.text().strip()

    # --- the ChatGPT sign-in ----------------------------------------------
    def _sync_signin(self):
        """The sign-in row: who is signed in, and the button that changes it."""
        signed = self._plan.signed_in()
        if signed:
            who = self._plan.account() or "your ChatGPT account"
            text = f"Signed in as {who}"
            if not self._plan.plan_enabled():
                text += " (plan usage not granted)"
        else:
            text = "Not signed in"
        self.signin_status.setText(text)
        self.signin_btn.setVisible(not signed)
        self.signout_btn.setVisible(signed)
        busy = self._plan_thread is not None
        self.signin_btn.setEnabled(not busy)
        self.signout_btn.setEnabled(not busy)

    def _sign_in(self):
        if self._plan_thread is not None:
            return
        self._plan_thread = _PlanThread(self._plan, "sign_in", self)
        self._progress = QProgressDialog(
            "Finish signing in with ChatGPT in your browser.", "Cancel", 0, 0, self)
        self._progress.setWindowTitle("Continue with ChatGPT")
        self._progress.setMinimumDuration(0)
        self._progress.canceled.connect(self._cancel_sign_in)
        self._plan_thread.done.connect(self._on_signed_in)
        self._sync_signin()
        self._plan_thread.start()
        self._progress.show()

    def _cancel_sign_in(self):
        if self._plan_thread is not None:
            self._plan_thread.cancelled = True

    def _on_signed_in(self, outcome):
        ok, result = outcome
        self._end_plan_thread()
        if getattr(self, "_progress", None) is not None:
            self._progress.close()
            self._progress = None
        self._sync_signin()
        if not ok:
            if getattr(result, "code", None) != "cancelled":
                QMessageBox.warning(self, "ChatGPT sign-in", str(result))
            return
        if not result:
            QMessageBox.information(
                self, "ChatGPT sign-in",
                "You are signed in, but ChatGPT plan usage was not granted, so the "
                "assistant can't use your plan. Your plan or workspace may not "
                "allow it; you can use an API key instead.")
        elif not self._plan.welcomed():
            box = QMessageBox(self)
            box.setWindowTitle("You're using your ChatGPT plan")
            box.setText("You're using your ChatGPT plan")
            from .chatgpt_plan import USAGE_URL
            box.setInformativeText(
                "Eligible usage in this app uses your ChatGPT plan. Manage usage in "
                f'your <a href="{USAGE_URL}">ChatGPT settings</a>.')
            box.setTextFormat(Qt.RichText)
            box.addButton("Got it", QMessageBox.AcceptRole)
            box.exec()
            self._plan.set_welcomed()
        self._set_models_note()
        self._start_refresh(manual=False)

    def _sign_out(self):
        if self._plan_thread is not None:
            return
        self._plan_thread = _PlanThread(self._plan, "sign_out", self)
        self._plan_thread.done.connect(self._on_signed_out)
        self._sync_signin()
        self._plan_thread.start()

    def _on_signed_out(self, outcome):
        ok, confirmed = outcome
        self._end_plan_thread()
        self._sync_signin()
        if ok and not confirmed:
            QMessageBox.information(
                self, "ChatGPT sign-out",
                "Signed out here. OpenAI did not confirm the sign-out, so you may "
                "also want to disconnect XSLOPE Studio in your ChatGPT settings.")

    def done(self, result):
        """Closing the dialog while a sign-in waits on the browser cancels it and
        lets its thread end first (a QThread destroyed while running aborts)."""
        if self._plan_thread is not None:
            self._plan_thread.cancelled = True
            self._plan_thread.wait(3000)
        super().done(result)

    def _end_plan_thread(self):
        thread, self._plan_thread = self._plan_thread, None
        if thread is not None:
            thread.wait(2000)
            thread.deleteLater()

    def _start_refresh(self, manual=False):
        """Enumerate the provider's models in the background, and — at most once
        a day — refresh the recommendations manifest with it."""
        if self._runner is not None and self._runner.isRunning():
            return
        prov = self.provider.currentData()
        settings = self._settings()
        want_manifest = manual or model_list.manifest_due(settings)
        want_models = not self._needs_key_first()
        if not (want_models or want_manifest):
            return
        from ..runners import AssistantModelsRunner
        self._runner = AssistantModelsRunner(
            prov, api_key=self.api_key.text().strip(),
            base_url=(self.base_edit.text().strip() or None),
            want_models=want_models, want_manifest=want_manifest, parent=self)
        self._runner.listed.connect(self._on_models_listed)
        self._runner.finished.connect(self._on_refresh_finished)
        if manual:
            self.refresh_btn.setEnabled(False)
        self._runner.start()

    def _on_models_listed(self, payload):
        """Apply one enumeration result. Runs on the GUI thread, so this is also
        where the cache and the manifest are written."""
        if not isinstance(payload, dict):
            return
        provider = payload.get("provider")
        if provider != self.provider.currentData():
            return                       # the user moved on; the answer is stale
        settings = self._settings()
        if payload.get("manifest") is not None or payload.get("manifest_checked"):
            model_list.store_manifest(settings, payload.get("manifest"))
        models = payload.get("models")
        keep = self.current_model()
        if models:
            model_list.save_cached(settings, provider, models)
            # The live list, plus the shipped ids a provider's endpoint is known
            # to leave out (Z.ai's V models); the caption still counts only what
            # the provider listed.
            shown, _ = model_list.resolve_models(provider, live=models)
            self._populate(shown, "live", keep=keep)
            self._listed = len(models)
            self._set_models_note()
        else:
            # Nothing live: keep whatever is showing, but re-apply the overlay in
            # case the manifest is what changed.
            cached = model_list.load_cached(settings, provider)
            shown, source = model_list.resolve_models(provider, cached=cached)
            self._populate(shown, source, keep=keep)
            self._set_models_note(error=payload.get("error", ""))

    def _on_refresh_finished(self):
        self.refresh_btn.setEnabled(True)
        if self._runner is not None:
            self._runner.deleteLater()
            self._runner = None

    # --- the capability note ---------------------------------------------
    def _refresh_caps_note(self):
        """Set the cost / tool / vision note for the current provider+model. Vision
        can depend on the chosen model (e.g. Z.ai's GLM-V models), so this also runs
        when the model changes, not just the provider."""
        spec = self._spec()
        needs_key = spec["needs_key"]
        if spec.get("signin"):
            cost = ("Uses your ChatGPT plan — no API key and no per-token charge; "
                    "the plan's usage limits apply.")
        else:
            cost = ("Local model — no key needed; runs on your machine, free."
                    if not needs_key else
                    "Hosted model — billed per token to your API account.")
        tools = spec.get("tools")
        tool_note = ("Tool use (run code): supported." if tools is True else
                     "Tool use (run code): not supported — chat only." if tools is False
                     else "Tool use (run code): depends on the local model you pick.")
        # Vision can be per-model (Kimi, GLM-V, an Ollama tag). The selection
        # isn't saved yet, so resolve it from the currently shown model name.
        vis = model_is_vision(self.provider.currentData(), self.current_model())
        vision_note = ("  Vision (images): supported." if vis is True else
                       "  Vision (images): not on this model — it cannot read a "
                       "sketch." if vis is False else "")
        cache = " Prompt caching reduces repeat-turn cost." if spec.get("prompt_cache") else ""
        self.note.setText(f"{cost}\n{tool_note}{vision_note}{cache}")

        # The relocated capability warning (was a caption in the dock).
        if tools is False:
            warn = "This model has no tool support — it can chat but can't run code."
        elif tools is None:
            warn = ("Running code needs a tool-calling model; some local models "
                    "don't support it, so run-code may not work.")
        else:
            warn = ""
        self.caps_warn.setText(warn)
        self.caps_warn.setVisible(bool(warn))

    def _save(self):
        prov = self.provider.currentData()
        if self._spec()["needs_key"]:
            key = self.api_key.text().strip()
            if key and any(ch.isspace() for ch in key):
                QMessageBox.warning(self, "Invalid API key",
                                    "That doesn't look like an API key — it contains "
                                    "spaces or line breaks. Paste only the key "
                                    "(e.g. starts with 'sk-').")
                return                     # keep the dialog open
            self._config.set_api_key(prov, key)
        model = self.current_model()
        base = self.base_edit.text().strip() if self._spec().get("base") else None
        self._config.set_selection(prov, model, base)
        self._config.set_confirm_before_run(self.confirm.isChecked())
        self.accept()
