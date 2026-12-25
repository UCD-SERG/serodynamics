# Claude / AI agent instructions for serodynamics

This file is read by Claude Code sessions and by the `@claude` GitHub
review agent. The canonical, detailed contributor guide lives in
[`.github/copilot-instructions.md`](.github/copilot-instructions.md) —
**follow it** for setup, build, test, documentation, and style. This
file adds review-specific emphasis on top of that guide.

## Code review runs on request only

No review runs automatically on this repository's pull requests.
Opening a pull request, pushing to one, or marking one ready for review starts
nothing, and no `review / claude-review` check run appears for it, so an agent
told to wait for a clean review verdict waits forever, with nothing in the
check-run list to show that the review is absent rather than pending.

Two separate switches hold that state, and both are in this repository's
workflows rather than in any setting:
`claude-code-review.yml`'s `pull_request:` trigger is commented out, and
`claude.yml`'s job carries `if: false`.
Derive the state from the files rather than from a commit, since the two halves
landed separately:

```bash
awk '/^on:/{f=1} f&&/^[a-z_]+:/&&!/^on:/{exit} f' .github/workflows/claude-code-review.yml
grep -n 'if: false' .github/workflows/claude.yml
```

To start a review, comment on the pull request with either:

- `/review` as a standalone leading token: it must begin the body, and be
  followed by whitespace or nothing, so `/reviewer` does not count; or
- an `@claude review` mention. A comment merely containing the string
  `@claude` is not enough. `dispatch-on-comment`'s pre-filter lets it through,
  but the dispatch step then asks `Morrison-Lab/gha`'s `detect-review-request`
  action whether the mention is a review request rather than an agent task, and
  only a review request dispatches. A mention that is not a review request
  usually gets a reply saying the agent is off, but not always: a second action,
  `detect-bot-mention`, decides whether the `@claude` text is really addressed
  to the bot, and a mention it rules out, such as one quoted in prose or in a
  code block, is skipped without a reply. That step is
  `continue-on-error`, and an empty result counts as genuine, so an error there
  produces the reply rather than silence.

In both cases the commenter must be a non-bot `OWNER`, `MEMBER`, or
`COLLABORATOR`; the `dispatch-on-comment` job gates on exactly that.
The `@claude` path is local to this repository and exists only because the
agent is off: with dispatch gated on `/review` alone, every `@claude review`
went unanswered (#285).

Each request reviews one commit, and its six `review / *` check runs attach to
the head it ran against.
A later push moves the head, and the verdict does not follow it: the new head
carries no review at all, so `review / require-clean-verdict` reports nothing
rather than reporting a stale pass.
Comment `/review` again after the last push of every round, and read the
verdict off that commit's own check runs.

Re-enabling the agent takes three steps, not two: uncomment `claude.yml`'s own
trigger block (`issue_comment`, `pull_request_review_comment`, `issues`,
`pull_request_review`), delete the job's `if: false`, and delete the `@claude`
branch from `claude-code-review.yml`'s `dispatch-on-comment`.
That last step is not optional.
Leaving it in place gives `@claude review` two dispatchers, the reusable
workflow's own matcher and this repository's job, which is #277: two paid
review runs per request, against possibly different heads, since neither waits
for the other.

Re-enabling automatic review on pull request events is a separate switch:
uncomment `claude-code-review.yml`'s `pull_request:` trigger.

Note also that `review / require-review` and `review / claude-review` must stay
out of the branch ruleset's required checks while automatic review is off, or
every pull request blocks on a status that never arrives.

This much is stated here rather than left to
[`.github/copilot-instructions.md`](.github/copilot-instructions.md), against
this file's usual deference to it, because an agent auto-loads this file and
the failure it prevents is a loop that never terminates.
That file's "AI code review runs on request only" section carries the rest.

## ai-config plugin

`.claude/settings.json` registers the
[`Morrison-Lab/ai-config`](https://github.com/Morrison-Lab/ai-config) Claude
Code plugin marketplace — the corpus one of this file's review guidelines
cites (`shared/` fragments, skills, memories) — and enables its plugin, whose
skills load as `ai-config:`-namespaced commands.

On web/cloud, where `~/.claude` starts empty, Claude Code installs the plugin
from that marketplace at every session start.

On a local checkout Claude Code does not install it: the marketplace
registers once you accept the workspace trust dialog, but a GitHub-sourced
plugin enabled only by a repo's `.claude/settings.json` is never installed
automatically (Claude Code v2.1.195+), so run
`claude plugin install ai-config@Morrison-Lab` once, and refresh it with
`claude plugin update ai-config@Morrison-Lab` (auto-update is off by default
for third-party marketplaces).

The `@claude` CI reviewer cannot get the plugin from `.claude/settings.json`
(a headless run in an untrusted checkout ignores the repo's
`extraKnownMarketplaces`); it gets the same plugin through
`Morrison-Lab/gha`'s `claude-code-review.yml` `use-ai-config` input (on by
default), plus any committed `.claude/skills/`.

## Lab-wide style authority

Follow the
[UCD-SeRG Lab Manual coding-style chapter](https://ucd-serg.github.io/lab-manual/coding-style.html)
first; fall back to the [tidyverse style guide](https://style.tidyverse.org)
only where the lab manual is silent. Where the two conflict, the lab
manual wins.

## Idiomatic-code review focus

Beyond correctness, flag code that is functionally fine but
unnecessarily convoluted or non-idiomatic, and suggest the idiomatic
form. Treat these as in-scope review findings, not optional nits:

- **Data-masking in tidy-selection contexts.** Flag the `.data` pronoun
  (`.data$x`, `.data[[var]]`) used inside *selection* contexts —
  `select()`, `rename()`, `summarize(.by = )` / `group_by()`,
  `across(.cols = )`, `pivot_*(names_from = )`, and join `by =`. Use
  `all_of()` / `any_of()` to select columns named by a variable, and
  bare column names (or `all_of()`) in `.by`. The `.data` pronoun
  belongs in *data-masking* verbs (`mutate()`, `filter()`,
  `summarize()` expressions), not in selection. Note that
  `.data[[var]]` in a selection context is a *soft* deprecation, so it
  may not emit a warning at runtime — flag it on sight.

- **Branching that only varies columns.** Flag `if`/`else` whose sole
  purpose is to vary which columns are selected, renamed, or joined.
  These usually collapse into a single `any_of()` / `all_of()`
  selection (e.g. `select(any_of(c(..., "Stratification" = strat)))`)
  or a single join with a tidyselect `by =`, removing the branch
  entirely.

- **Base `merge()` over dplyr joins.** Prefer `dplyr::left_join()` /
  `right_join()` with `by = join_by(...)` for clarity and consistency
  with the rest of the codebase.

- **dplyr `*_join()` calls must set `relationship`.** Flag any
  `dplyr::left_join()` / `right_join()` / `inner_join()` / `full_join()`
  that omits the `relationship` argument. Stating the expected
  cardinality explicitly (e.g. `relationship = "many-to-one"`) makes the
  join's intent clear and turns an unexpected many-to-many match into an
  error instead of a silent row explosion. Filtering joins
  (`semi_join()` / `anti_join()`) are out of scope here — they return at
  most one row per left-hand row and so cannot duplicate rows. See
  [PR #240](https://github.com/UCD-SERG/serodynamics/pull/240/changes#diff-58597f8513171a9da41d8e6c89e4230df8879139a10dd2422aa659aa496dd29eR52-R58)
  for an example.

- **Near-duplicate stratified / unstratified paths.** Prefer one
  parameterized pipeline over two near-identical branches.

- Generally: when a more declarative tidyverse construct expresses the
  same thing with less control flow, say so and show the simpler form.

- **Roxygen doc reuse and `...` passthrough.** Flag a `@param` description
  or a prose section copy-pasted between roxygen blocks instead of using
  [roxygen2's tag-reuse tags](https://roxygen2.r-lib.org/reference/tags-reuse.html)
  (`@inheritParams`, `@inheritDotParams`, `@inheritSection`) — reused docs
  stay in sync when the source function's docs change; copy-pasted docs
  silently drift. Also flag a wrapper function that manually re-declares
  and relays arguments it never touches itself instead of forwarding
  [`...`](https://adv-r.hadley.nz/functions.html?q=dot-dot#fun-dot-dot-dot)
  straight to the subfunction (documented via `@inheritDotParams`). This is
  a global standing rule from the
  [`Morrison-Lab/ai-config`](https://github.com/Morrison-Lab/ai-config) corpus
  (`shared/coding/reuse-docs-and-args.md`).

## Deprecation strictness

The test suite sets `options(lifecycle_verbosity = "error")` (see
`tests/testthat/setup.R`), so lifecycle deprecations — including
`.data`-in-tidyselect — fail the tests rather than passing silently.
Keep new code free of deprecated calls.
