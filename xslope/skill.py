"""Install the XSLOPE skill for a coding agent in the current folder.

``xslope-skill`` writes the skill shipped with this package to
``.claude/skills/xslope/SKILL.md``, where Claude Code finds it as the ``/xslope``
command, and points ``AGENTS.md``, the file Codex reads at the start of a
session, at the same file. Running it again after upgrading XSLOPE refreshes the
skill. An ``AGENTS.md`` that already exists keeps its contents; the pointer is
added once.
"""

import os
import sys
from importlib import resources

SKILL_PATH = os.path.join(".claude", "skills", "xslope", "SKILL.md")
HEADER = "---\nname: xslope\ndescription: XSLOPE Analysis Skill\n---\n\n"
AGENTS_LINE = ("For slope stability work with the xslope Python package, follow the "
               "XSLOPE skill in .claude/skills/xslope/SKILL.md.")


def install(folder="."):
    """Write the skill and the AGENTS.md pointer into ``folder``; return the
    paths written."""
    body = (resources.files("xslope") / "resources" / "xslope_skill.md").read_text(
        encoding="utf-8")
    skill = os.path.join(folder, SKILL_PATH)
    os.makedirs(os.path.dirname(skill), exist_ok=True)
    with open(skill, "w", encoding="utf-8", newline="\n") as f:
        f.write(HEADER + body)
    written = [skill]

    agents = os.path.join(folder, "AGENTS.md")
    old = ""
    if os.path.exists(agents):
        with open(agents, encoding="utf-8") as f:
            old = f.read()
    if AGENTS_LINE not in old:
        sep = "" if not old else ("\n" if old.endswith("\n") else "\n\n")
        with open(agents, "a", encoding="utf-8", newline="\n") as f:
            f.write(sep + AGENTS_LINE + "\n")
        written.append(agents)
    return written


def main():
    for path in install(os.getcwd()):
        print(f"wrote {os.path.relpath(path)}")
    print("Claude Code: start with /xslope. Codex: reads AGENTS.md on its own.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
