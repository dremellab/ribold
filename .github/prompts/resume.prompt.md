---
description: Resume work from HANDOFF.md in a fresh session
---
Read HANDOFF.md at the repo root. Then:

1. Summarize current state in at most 5 lines: goal, what's done, what's in progress, what's broken.
2. Verify the state rather than trusting the file: run `git status` and `git log --oneline -5`, and check that the files listed under "Files touched" exist and match the described state. Flag any mismatch.
3. If HANDOFF.md lists validation commands, run the quickest one (dry-run, stub, or unit test) and report the result. Do not run anything long-running, destructive, or that writes outside the repo without asking.
4. State the first item under "Next steps" and propose a concrete plan for it in 3 bullets or fewer.
5. List any open problems or gotchas from the file that affect that first step.

If HANDOFF.md is missing or empty, say so and ask me for the goal instead of guessing.

Do not start making changes until I confirm the plan.