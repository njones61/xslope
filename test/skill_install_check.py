"""Check ``xslope-skill``, the command that installs the XSLOPE skill in a folder.

A. In an empty folder it writes ``.claude/skills/xslope/SKILL.md`` (the header
   Claude Code needs, then the skill shipped in the package, unchanged) and an
   ``AGENTS.md`` that points Codex at it.
B. Running it again refreshes a SKILL.md that has gone stale and adds nothing to
   AGENTS.md.
C. An AGENTS.md the user already wrote keeps every line; the pointer is added
   once, on a line of its own.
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
    with open(path, encoding="utf-8") as f:
        return f.read()


def run():
    from xslope import skill

    fails = []
    body = _read(os.path.join(_REPO, "xslope", "resources", "xslope_skill.md"))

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
        sk = os.path.join(d, ".claude", "skills", "xslope", "SKILL.md")
        ag = os.path.join(d, "AGENTS.md")
        if rc != 0:
            fails.append(f"A: main() returned {rc}")
        if not os.path.exists(sk):
            fails.append("A: no .claude/skills/xslope/SKILL.md")
        else:
            text = _read(sk)
            if not text.startswith("---\nname: xslope\ndescription: "):
                fails.append("A: SKILL.md does not open with the name/description header")
            if not text.endswith(body) or text[: -len(body)] != skill.HEADER:
                fails.append("A: SKILL.md is not the header followed by the shipped skill")
        if not os.path.exists(ag) or _read(ag) != skill.AGENTS_LINE + "\n":
            fails.append("A: AGENTS.md is missing or is not the one pointer line")
        if "SKILL.md" not in out.getvalue() or "AGENTS.md" not in out.getvalue():
            fails.append(f"A: the command did not say what it wrote: {out.getvalue()!r}")

        # B. run again over a stale skill
        with open(sk, "w", encoding="utf-8") as f:
            f.write("stale")
        skill.install(d)
        if _read(sk) != skill.HEADER + body:
            fails.append("B: a second run did not refresh SKILL.md")
        if _read(ag).count(skill.AGENTS_LINE) != 1:
            fails.append("B: a second run added the pointer to AGENTS.md again")

    with tempfile.TemporaryDirectory(prefix="xslope_skill_") as d:
        # C. the user's own AGENTS.md, without a final newline
        ag = os.path.join(d, "AGENTS.md")
        mine = "# My project\n\nUse metric units."
        with open(ag, "w", encoding="utf-8") as f:
            f.write(mine)
        skill.install(d)
        skill.install(d)
        text = _read(ag)
        if not text.startswith(mine + "\n"):
            fails.append("C: the user's AGENTS.md lines were not kept as written")
        if text.count(skill.AGENTS_LINE) != 1:
            fails.append("C: the pointer is not in AGENTS.md exactly once")
        if (skill.AGENTS_LINE + "\n") not in text.splitlines(keepends=True):
            fails.append("C: the pointer does not sit on a line of its own")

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
