"""Check ``xslope-skill``, the command that installs the XSLOPE skill in a folder.

A. In an empty folder it saves the skill shipped in the package as
   ``xslope_skill.md``, less the ``/xslope`` command's ``$ARGUMENTS`` placeholder, and writes ``CLAUDE.md`` and ``AGENTS.md`` each holding
   the one line that points to it. The line names the file; it does not import it
   (Claude Code's ``@file``), so the skill is not loaded into every session.
B. Running it again refreshes a skill file that has gone stale and adds nothing to
   either pointer file.
C. A CLAUDE.md or AGENTS.md the user already wrote keeps every line; the pointer
   is added once, on a line of its own.
D. ``pyproject.toml`` declares the command, so ``pip install xslope`` provides it.

Everything happens in a scratch folder; the repository is not written.
"""

import contextlib
import io
import os
import sys
import tempfile

_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)


def _read(path):
    """The file's text, or "" when it does not exist (reported, not raised)."""
    if not os.path.exists(path):
        return ""
    with open(path, encoding="utf-8") as f:
        return f.read()


def run():
    from xslope import skill

    fails = []
    shipped = _read(os.path.join(_REPO, "xslope", "resources", "xslope_skill.md"))
    body = shipped.replace(skill.COMMAND_BLOCK, "", 1)
    if shipped.count(skill.COMMAND_BLOCK) != 1:
        fails.append("A: the shipped skill no longer has the /xslope request block "
                     "the installer leaves out; update COMMAND_BLOCK")
    names = ("CLAUDE.md", "AGENTS.md")

    with tempfile.TemporaryDirectory(prefix="xslope_skill_") as d:
        # A. a fresh folder, through main() as the command runs it
        cwd = os.getcwd()
        out = io.StringIO()
        try:
            os.chdir(d)
            with contextlib.redirect_stdout(out):
                rc = skill.main()
        finally:
            os.chdir(cwd)
        sk = os.path.join(d, "xslope_skill.md")
        if rc != 0:
            fails.append(f"A: main() returned {rc}")
        if not os.path.exists(sk) or _read(sk) != body:
            fails.append("A: xslope_skill.md is missing or is not the shipped skill")
        if "$ARGUMENTS" in _read(sk):
            fails.append("A: the installed skill still carries the /xslope placeholder")
        if "@" in skill.POINTER or "xslope_skill.md" not in skill.POINTER:
            fails.append("A: the pointer does not simply name xslope_skill.md")
        for n in names:
            p = os.path.join(d, n)
            if not os.path.exists(p) or _read(p) != skill.POINTER + "\n":
                fails.append(f"A: {n} is missing or is not the one pointer line")
            if n not in out.getvalue():
                fails.append(f"A: the command did not say it wrote {n}")
        if sorted(os.listdir(d)) != sorted(("xslope_skill.md",) + names):
            fails.append(f"A: unexpected files written: {sorted(os.listdir(d))}")

        # B. run again over a stale skill
        with open(sk, "w", encoding="utf-8") as f:
            f.write("stale")
        skill.install(d)
        if _read(sk) != body:
            fails.append("B: a second run did not refresh xslope_skill.md")
        for n in names:
            if _read(os.path.join(d, n)).count(skill.POINTER) != 1:
                fails.append(f"B: a second run added the pointer to {n} again")

    with tempfile.TemporaryDirectory(prefix="xslope_skill_") as d:
        # C. the user's own files, one without a final newline
        mine = {"CLAUDE.md": "# My project\n\nUse metric units.",
                "AGENTS.md": "Run the tests before committing.\n"}
        for n, text in mine.items():
            with open(os.path.join(d, n), "w", encoding="utf-8") as f:
                f.write(text)
        skill.install(d)
        skill.install(d)
        for n, text in mine.items():
            got = _read(os.path.join(d, n))
            if not got.startswith(text.rstrip("\n") + "\n"):
                fails.append(f"C: the user's {n} lines were not kept as written")
            if got.count(skill.POINTER) != 1:
                fails.append(f"C: the pointer is not in {n} exactly once")
            if (skill.POINTER + "\n") not in got.splitlines(keepends=True):
                fails.append(f"C: the pointer does not sit on a line of its own in {n}")

    # D. the command is declared
    if 'xslope-skill = "xslope.skill:main"' not in _read(os.path.join(_REPO, "pyproject.toml")):
        fails.append("D: pyproject.toml does not declare xslope-skill")
    return fails


if __name__ == "__main__":
    failures = run()
    for f in failures:
        print("FAIL", f)
    print("All skill install checks passed." if not failures else f"{len(failures)} failed")
    sys.exit(1 if failures else 0)
