"""Install the XSLOPE skill for a coding agent in the current folder.

``xslope-skill`` saves the skill shipped with this package as ``xslope_skill.md``
and adds one line pointing to it to ``CLAUDE.md`` and ``AGENTS.md``, the files
Claude Code and Codex read at the start of every session. The line names the
file rather than importing it, so the skill is read when the work calls for it,
not loaded into every session. Running the command again after upgrading XSLOPE
refreshes the skill. Files that already exist keep their contents; the pointer
is added once.
"""

import os
import sys
from importlib import resources

SKILL_FILE = "xslope_skill.md"
POINTER_FILES = ("CLAUDE.md", "AGENTS.md")
# The /xslope command's placeholder for the typed request; meaningless in a file
# an agent reads on its own, so the installed copy leaves it out.
COMMAND_BLOCK = "## User Request\n\n$ARGUMENTS\n\n---\n\n"
POINTER = ("For slope stability work with the xslope Python package, read "
           "xslope_skill.md in this folder first and follow it.")


def install(folder="."):
    """Write the skill and the pointer lines into ``folder``; return the paths
    written."""
    body = (resources.files("xslope") / "resources" / "xslope_skill.md").read_text(
        encoding="utf-8").replace(COMMAND_BLOCK, "", 1)
    skill = os.path.join(folder, SKILL_FILE)
    with open(skill, "w", encoding="utf-8", newline="\n") as f:
        f.write(body)
    written = [skill]

    for name in POINTER_FILES:
        path = os.path.join(folder, name)
        old = ""
        if os.path.exists(path):
            with open(path, encoding="utf-8") as f:
                old = f.read()
        if POINTER in old:
            continue
        sep = "" if not old else ("\n" if old.endswith("\n") else "\n\n")
        with open(path, "a", encoding="utf-8", newline="\n") as f:
            f.write(sep + POINTER + "\n")
        written.append(path)
    return written


def main():
    for path in install(os.getcwd()):
        print(f"wrote {os.path.relpath(path)}")
    print("Claude Code and Codex will find the skill in this folder.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
