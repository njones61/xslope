---
title: "Agentic Coding with XSLOPE"
description: "Using an AI coding agent such as Claude Code or OpenAI Codex with the XSLOPE Python package and the /xslope skill to build models, run analyses, and automate studies outside Studio."
---

# Agentic Coding with XSLOPE

XSLOPE is a Python package, which makes it a natural tool for AI coding agents.
Every part of it can be called from a script: the input workbook, the limit
equilibrium, seepage, and finite element engines, the searches, the plots, and the
analysis report. An agent works in a folder on your computer. You describe the job
in plain language, and it writes the Python, runs it, checks the results, and fixes
its own mistakes. That goes well beyond building one model. An agent can run a
parameter study, analyze a folder of cross sections, compare every method on a
design, reproduce a published example, or turn a one-time analysis into a script
you can run again. Work that once took days of scripting takes a few sentences.

[Claude Code](https://claude.com/claude-code) and
[OpenAI Codex](https://developers.openai.com/codex) are two such agents. Both run in
a terminal or an editor, and both are included with the paid Claude and ChatGPT
plans, so the work runs on a subscription you may already have rather than on an
API key.

## Studio's assistant or a coding agent

This page gives guidelines and instructions for working with XSLOPE through a
coding agent, outside Studio. Studio's own AI assistant is described on the
[AI Assistant](../studio/assistant.md) page. The assistant works inside Studio on
the one model you have open, so it is the better choice for building and checking
a single model. A coding agent works across files and folders, so it is the better
choice for work that spans many models or runs. The two work together. A model an
agent builds is an ordinary input workbook that opens in Studio for a visual check,
and a model built in Studio can go to an agent for a study.

## Setting up

Setting up a coding agent to work with XSLOPE takes four steps.

1. **Install XSLOPE.** The agent's scripts call the XSLOPE Python package, so
   install it first: `pip install "xslope[fem]"`. The `fem` extra adds seepage
   and finite element analysis; see [Python package](../getting_started/install.md#python-package).
2. **Install an agent.** Install [Claude Code](https://claude.com/claude-code) or
   [OpenAI Codex](https://developers.openai.com/codex), and sign in with your Claude
   or ChatGPT account.
3. **Make a project folder.** An agent works in the folder you open it in. Make
   one for the job and keep its input workbooks, scripts, and results there, so the
   agent can find them and you can see what it made.
4. **Give the agent the XSLOPE skill.** The skill teaches the agent how XSLOPE
   works. The next section shows how to add it.

## The XSLOPE skill {#claude-code-skill}

An agent knows Python but not XSLOPE, and the XSLOPE skill fills that gap. It is a
reference file, [xslope.md](claude/xslope.md), that describes the input template,
the analysis functions, and the modeling rules the engine expects. With it, the
agent writes working code on the first try instead of guessing. How you add it
depends on the agent.

In Claude Code, the skill becomes the `/xslope` command. If you cloned the XSLOPE
repository, it is already set up. Otherwise, save [xslope.md](claude/xslope.md) in
your project folder as `.claude/skills/xslope/SKILL.md`, with these lines above its
first heading:

```yaml
---
name: xslope
description: XSLOPE Analysis Skill
---
```

To use it, start a session with `/xslope` and your request:

```text
/xslope Build an input workbook from this diagram. [paste or attach the image]
```

The skill then stays loaded for the rest of the conversation, so later requests can
be in plain language. Given a diagram, the agent reads the geometry, materials,
water, and loads from the image, asks for anything the drawing leaves out, writes
the workbook, and plots the inputs for you to check.

Other agents, such as Codex, read the same file. Save [xslope.md](claude/xslope.md)
in the project folder and tell the agent to follow it. To have Codex read it every
session, name it in the folder's `AGENTS.md`, the instructions file Codex reads when
it starts.

## Good practice

- **Describe the problem as an engineer would.** Give the geometry, the materials
  and their strengths, the water conditions, the loads, and the units (metric:
  m, kN/m³, kPa; or English: ft, pcf, psf). Say which analysis you want and why.
- **Draw clearly.** Label coordinates, dimensions, and material properties. Mark a
  water table with the standard inverted triangle (▽) and label it; a dashed line
  alone can be read as a material boundary.
- **Check the section before any analysis.** Ask the agent to plot the inputs and
  show you the plot. A wrong layer or a misplaced water table is easy to see in the
  picture and hard to find in a factor of safety.
- **Check the answer against something independent.** A hand calculation, an
  infinite-slope estimate, a published example, or a second method. Ask the agent
  to make the comparison and say how close it is.
- **Keep models as input workbooks.** Ask for an `.xlsx` built from the XSLOPE
  template rather than a model held only in a script. You can open it in Studio,
  check it, and reuse it.
- **Read the code it writes.** The agent's scripts are short and plain Python.
  Read them before relying on a result, and keep them with the results, so the
  study can be run again.
- **Ask it to explain.** When a result surprises you, ask why: which surface
  controls, which material governs, what changed between two runs.

## Example prompts

Each prompt below is written as you would type it to the agent, in a folder holding
the files it names.

**Build a model from a sketch.**

```text
Here is a photo of the cross section from the site report. Build an XSLOPE input
workbook for it in metric units and plot the inputs so I can check the geometry.
Ask me for any property the sketch doesn't give.
```

**Change the model and re-run.**

```text
The factor of safety is too low. Add a 3 m high berm at the toe, 6 m wide, of the
embankment fill, and re-run the Spencer search.
```

**Compare the limit equilibrium methods.**

```text
Run a circular search on levee.xlsx with every limit equilibrium method XSLOPE has.
Give me a table of the factor of safety for each method and where each critical
circle enters and exits the ground, and tell me which method you would report.
```

**Factor of safety against pool level.**

```text
For dam.xlsx, set the reservoir level from 10 m to 30 m in 2 m steps. At each level,
run the seepage analysis and then a Spencer search with the seepage pore pressures.
Plot factor of safety against pool level, and save the plot and a CSV of the results.
```

**Run a folder of models.**

```text
Run every workbook in the models folder with Spencer's method and write a summary
to summary.xlsx: file name, factor of safety, and the critical circle's center and
radius. Flag any model with a factor of safety below 1.3.
```

**Reproduce a published example.**

```text
The attached PDF is a worked example of a slope with a weak clay layer. Build the
model in XSLOPE, analyze it with the same method the example uses, and compare your
factor of safety and critical surface with the published ones. Explain any
difference.
```

**Make a study repeatable.**

```text
Turn what we just did into a script, drawdown_study.py, that takes an input
workbook and a list of drawdown levels, runs the rapid drawdown analysis at each
one, and writes the results table and plot. Add a short README that says how to
run it.
```

## See also

- [AI Assistant](../studio/assistant.md): the assistant inside Studio.
- [API reference](../api/fileio.md): the modules an agent's scripts call.
