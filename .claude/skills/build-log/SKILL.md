---
name: build-log
description: Write to Will's Notion after a change lands - the "My Websites Creation" build log, the living documents (Explain My Code, User Testing Kit) and the "Where things stand" status at the top of the build log. Use whenever a new feature, visible change, meaningful bug fix, physics change or mistake is committed, or Will asks for screenshots.
---

# Build log and living documents

Keep all Notion writing short. Never create or write to Diary pages.

## Build log: "My Websites Creation" (id 416c4fda4ef4813fa741fda5b6f61f5b, under EPQ Main Hub)

Write without being asked when something worth noting lands: a new feature,
a visible change, a bug fix that matters, a physics change, a mistake. Skip
pure tweaks (colour nudges, wording, repeated fine tuning of one thing).

- One `## <D Mon> — <what was added>` heading per day, dated by the commit
  date (`git log --date=short`), never the chat date. If that day's heading
  exists, add to it and widen its title if needed.
- Bullets: `<b>Short name:</b> what it does, one sentence`. Add why only if
  it isn't obvious, and a source if the physics needs one. Group related
  commits into one bullet.
- Callouts only for a mistake or an open decision. No commit hashes, Stage
  numbers, file lists or slider-by-slider detail.
- Aim for under ~150 words per day.

## Living documents (Explain My Code flashcards, User Testing Kit)

Edit only the cards or tasks whose facts changed (physics, formulas,
numbers, features, buttons, labels). Add a card or task for a new feature.
If a card quotes text you changed, fix that one line. Update the "Last
checked against" commit/date line only after a Big change. Plain wording
Will can say himself.

## "Where things stand" (top of My Websites Creation)

My Websites Creation is the main source of context for any model working on
the EPQ. Its "Where things stand" callout, at the top under the intro
callout, says in at most ~10 lines: next deadline, current state of the site,
work in progress, open decisions, and the date last updated. Update it only
after a Big change, a decision or a deadline change. Keep the history in the
dated entries, not here.

Keep the page order: intro callout, status callout, Part 1 (before the
website), Part 2 (dated build log, oldest first). The page is for examiners
too, so nothing addressed to AI models goes on it, and no AI-use
declarations (Will declares once, in Project Q).

## EPQ Project Context (id 42bc4fda4ef481b8b6a2f5d9faadd2c2, under EPQ Main Hub)

Report state, bibliography, AI declaration list and notes for Claude (moved
out of the build log on 3 Dec 2026). When one of its facts changes, edit
that line, and remove to-dos once done.

## Screenshots (every new feature or visual change)

Without being asked, capture each new feature or visual change in the
state that shows it (open the card, toggle the mode, start the tour step).
Use headless Chrome over the DevTools protocol at 1440×900 (390×844 for
phone layouts) on the regenerated `index.html`; view each shot before
using it. Upload with Notion's create-file-upload, then place it under that
day's heading, before the bullets, as `<image source="file-upload://ID">`
with a one-line caption. Uploads expire after an hour, so place them
promptly. Never commit screenshots to the repo.

## Voice

Write as Will, first person: "I asked…", "my decision", "Claude checked…".
Plain sentences, no AI filler (pivotal, seamless, showcase), keep numbers,
sources and the reason for each decision.
