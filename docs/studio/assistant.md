---
title: "AI assistant for slope stability modeling — XSLOPE Studio"
description: "The AI assistant built into XSLOPE Studio: build a model from a sketch or a photograph of a cross section, run analyses, script parameter studies, and get results explained in plain language."
---

# AI Assistant

Studio has a chat assistant, docked at the right of the window. Ask it in plain
language to build or change the open model, run an analysis, study a parameter, or
explain a result. It can also read a sketch or a photograph of a cross section.

Examples of what you can ask:

- *"Add a piezo line 2 ft below the crest and re-run Spencer."*
- *"Vary the slope angle from 20° to 30° and plot FS vs. angle."*
- *"Why did the SSRM not converge?"*
- *"Build this slope from the attached sketch."* (with an image)

![The Assistant dock](images/assistant_dock.png)

[Tutorial W-1](../tutorials/w01_ai_assistant.md) walks through a session from a
drawing to a finished model.

---

## Setting it up

### Installing {#getting-the-assistant}

The packaged app (the macOS `.dmg` or the Windows `setup.exe`) includes everything
the assistant needs. From `pip`, add the `ai` extra:
`pip install "xslope[gui,ai]"`. Without it, Studio runs normally and the dock says
what is missing. See [Installation](index.md#installation).

### Choosing a provider and model {#choosing-a-model}

The assistant uses a model from a provider you choose. Press **Settings…** in the
dock to pick the provider and model and enter an API key.

| Provider | Description |
| --- | --- |
| **Claude** (Anthropic) | Billed per token to your Anthropic account. |
| **OpenAI / GPT** | Billed per token to your OpenAI account. |
| **ChatGPT plan** (sign in) | Uses a ChatGPT Plus or Pro subscription instead of an API key. See [Signing in with ChatGPT](#chatgpt-plan). |
| **Kimi** (Moonshot AI) | Billed per token to your Moonshot account. |
| **Z.ai (GLM)** | Billed per token to your Z.ai account. |
| **Ollama** (local) | Runs on your own computer: free, no key, and nothing leaves your machine. Some local models cannot run code; the caption in the dialog says so. |

![Assistant Settings dialog](images/assistant_settings.png)

Every model in the list can read an image, so any of them can build from a sketch.
Press **Refresh** to fetch the provider's current list; one model per provider is
marked **recommended**. You can also type any model name the provider accepts.

### API keys

| Provider | Create a key at |
| --- | --- |
| Claude (Anthropic) | [platform.claude.com/keys/api-keys](https://platform.claude.com/keys/api-keys) |
| OpenAI | [platform.openai.com/api-keys](https://platform.openai.com/api-keys) |
| Kimi (Moonshot AI) | [platform.kimi.ai/console/api-keys](https://platform.kimi.ai/console/api-keys) |
| Z.ai (GLM) | [z.ai/manage-apikey/apikey-list](https://z.ai/manage-apikey/apikey-list) |

A new account usually needs a payment method or a prepaid balance before its first
call. Most providers show a key only once, so copy it when you create it. Studio
stores the key in your operating system's keychain. If a link above no longer
works, sign in at the provider's site and look for API keys.

### Signing in with ChatGPT {#chatgpt-plan}

A ChatGPT Plus or Pro plan can pay for the assistant in place of an API key. Choose
**ChatGPT plan (sign in)** as the provider, and the API key field is replaced by a
**Continue with ChatGPT** button.

![Assistant settings with the ChatGPT plan chosen, before signing in: the Continue with ChatGPT button in place of the API key field](images/assistant_signin.png)

1. Click **Continue with ChatGPT**. Your browser opens OpenAI's sign-in page.
2. Sign in and approve the two permissions XSLOPE Studio asks for: your identity
   (name and email address) and use of your ChatGPT plan.
3. The browser shows **Signed in**. Return to Studio, which now names the account.

Press **Refresh** to list the models your plan offers. Use counts against the plan's
limits instead of being billed per token. On Plus, the assistant shares a five-hour
limit with ChatGPT itself; Pro has no five-hour limit. **Manage usage**, in the
dock's caption, opens ChatGPT's usage settings.

| Account | Description |
| --- | --- |
| ChatGPT Plus or Pro | Works. |
| ChatGPT Free | Not eligible. OpenAI's page offers an **Upgrade** button, and the sign-in does not finish. |
| An organization's workspace | Works only if the workspace's administrator allows open-source apps to use the plan. |

If your browser goes straight to a different ChatGPT account, such as a work
account, copy the address from the tab Studio opened and paste it into a private
(Incognito) window.

Studio renews the sign-in as you use it. After 30 days without use, OpenAI asks you
to sign in again. **Sign out**, in the same dialog, ends Studio's access.

### Claude plans with API credits {#claude-api-credits}

Claude Max, Ultra, and Team plans include a monthly credit for the Claude API, which
pays for the assistant's Claude calls. The credit is \$100 a month on Max and \$200
on Ultra. Team plans get \$20 for each Standard seat and \$100 for each Premium
seat, pooled and capped at \$500. Free, Pro, and Enterprise plans have none.

1. On claude.ai, in a web browser, open **Settings → Billing** (on a Team plan,
   **Organization settings → Billing**) and find **API credits**.
2. Link the Claude Console organization that should receive the credit. You can
   create one during this step.
3. In the [Claude Console](https://platform.claude.com), with that organization
   selected, open **Keys → API keys**, create a key, and enter it in Studio with
   **Claude (Anthropic)** as the provider.

Every key in the linked organization spends the credit. The credit does not carry
over to the next month. When it runs out, calls use any credit you have bought;
with none, they stop until the next month's credit arrives. Each plan links to one
organization, and only Anthropic support can change it. Anthropic's page on
[API credits for subscribers](https://platform.claude.com/docs/en/about-claude/api-credits-for-subscribers)
has the current amounts and terms.

---

## Using it

Type a request and press **Enter**. To include a sketch or a photograph, paste or
drop the image into the input box.

![Building from a sketch (vision)](images/assistant_vision.png)

- **Running code.** The assistant does its work by running short Python snippets.
  Each one appears in the chat as a collapsible **Ran code** block with its output.
  To review each snippet before it runs, tick **Confirm before running code** in
  the **Settings…** dialog.
- **Stop** halts the assistant at any point. A single snippet is stopped
  automatically after ten minutes.
- **Figures** the assistant plots appear in the chat. Other files it writes, such
  as a CSV or a report, are listed as links, and **Files…** opens the folder that
  holds them.
- **New chat** starts a fresh conversation.

![Confirm before running code](images/assistant_confirm.png)

### What it does to your model

- Every change appears on the canvas right away.
- Each change is one step on the [undo stack](editing.md#undo-and-redo), labeled
  (for example *"Assistant: materials, dloads"*), so **Undo** reverses it.
- The assistant changes the open project, not the file. Save the project to keep
  the result.

After every change, Studio runs the same [input checks](../usage/preflight.md) the
Run dialogs use and hands the findings to the assistant, which must fix them or tell
you why they stand. A change that causes a problem elsewhere, such as raising the
base of the model above circles that were tangent to it, is reported in the same
reply.

---

## Asking questions

Not every request has to change the model. Ask why a method behaves as it does,
whether XSLOPE can handle a case, where an input lives, or what a result means. The
answer comes from this documentation, as your installed version ships it, and ends
with a link to the page it came from.

The exchanges below are shortened examples; wording varies with the model.

**Theory**: *"Why does raising the water table lower my factor of safety?"*

> Strength on the slip surface depends on effective stress:
> τ_f = c' + (σ_n − u)·tan φ'. Pore water carries part of the normal load but adds no
> shear strength, so raising u shrinks the frictional term while the driving weight
> stays about the same. Cohesion is unaffected, which is why a φ = 0 analysis barely
> responds to the water table.
>
> [LEM overview](https://xslope.org/en/latest/lem/overview/)

**Capability**: *"Can I run Bishop on a non-circular surface?"*

> No. Bishop's method sums moments about the circle's center, so it needs a circular
> surface. Spencer is the usual choice on a non-circular surface, since it satisfies
> both force and moment equilibrium.
>
> [Bishop's method](https://xslope.org/en/latest/lem/bishop/)

**How-to**: *"Where do I set a tension crack?"*

> In **Global parameters** in Studio, or cells `main!D11` (crack depth) and
> `main!D12` (water depth in the crack) in the workbook. Or tick **Tension cutoff** in
> Run LEM, and XSLOPE finds the depth from each material's tensile strength, `t_cut`. The
> finite element engine reads only `t_cut`.
>
> [Tension Cracks](https://xslope.org/en/latest/lem/overview/#tension-cracks)

**Worked problems**: *"How do I model a tieback wall?"*

> Enter each tieback as a row in the reinforcement table with `Type = tieback`.
> The verification set has worked tieback problems checked against published results:
> [VP49](https://xslope.org/en/latest/verification/rocscience/#vp49),
> [VP58](https://xslope.org/en/latest/verification/rocscience/#vp58), and
> [VP59](https://xslope.org/en/latest/verification/rocscience/#vp59).

---

## Cost {#what-a-turn-costs}

A line under the input box shows the tokens used by the current turn and by the
conversation. *Cached* tokens are part of the input count, billed at a lower rate.

A routine question about a built model costs about 40,000 input tokens on Claude
Opus 5.5, nearly all of them cached. Building or editing a model takes more calls
and costs more.
[Tutorial W-1](../tutorials/w01_ai_assistant.md#what-it-costs) gives measured costs
for eight sessions.

On the [ChatGPT plan](#chatgpt-plan), use counts against the plan's limits instead.
On a Claude plan with a [monthly API credit](#claude-api-credits), the credit pays
first.

---

## Privacy

!!! warning "Your prompts leave your computer"
    Every hosted provider (Claude, OpenAI, the ChatGPT plan, Kimi, and Z.ai)
    receives your prompts, any attached images, and a summary of the open model.
    **Ollama stays on your computer.** Choose accordingly for sensitive work.

Snippets the assistant runs have your own access to files on your computer. Tick
**Confirm before running code** to review each one first.

---

## Studio's assistant or a coding agent

A coding agent such as Claude Code or Codex works outside Studio: with the XSLOPE
skill, it writes `.xlsx` input files from a description or a sketch and runs them
from scripts. Studio's assistant works on the model open in Studio. Use whichever
matches where you are working; [Agentic Coding with XSLOPE](../usage/agentic.md)
covers coding agents.
