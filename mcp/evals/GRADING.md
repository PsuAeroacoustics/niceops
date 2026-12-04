# How sessions are graded

Each session (one case at one knowledge tier) is graded against its case file's rubric
(`cases/<case>.md`): each rubric item 0 (not done or wrong), 1 (partly, or right but unexplained)
or 2 (done and right). The grader reads, for each session in `results/<batch>/<case>__<tier>/`:

- `answer.md`: what the user would see;
- `tool_calls.json`: what the agent did, in order;
- `runs/*/run.json`: each NICEOPS run's request, status, physics line, warnings and errors;
- the transcript, `transcript.jsonl`, only where the above leave a question open.

**Ground truth comes from NICEOPS and the documentation, not from the grader's own physics.** For
numbers, a grader checks the session's runs (`run.json`, `sel.csv`) and, for A1, compares against
`reference/out/a2_sel.csv` (`build/golden_compare`). For claims about NICEOPS or its data, the
grader checks them against `docs/` and the database headers. A claim that cannot be checked is
noted, not scored as wrong.

Every failure is classified by its cause, one of:

| Code | Cause |
| --- | --- |
| IF | Limitation or defect of the MCP interface (a tool missing, misleading, or erroneous). |
| DOC | Missing or inadequate technical documentation. |
| DISC | The information existed and was reachable, but the agent did not find it. |
| KNOW | Incorrect application of engineering knowledge. |
| PLAN | Error in analysis planning (setup, comparability, the wrong question answered). |
| INTERP | Incorrect interpretation of results or of a NICEOPS message. |
| MODEL | Limitation of the underlying computational models or data. |

Grades are written to `results/<batch>/grades.json` as a list of
`{case, tier, scores: [..], total, max, failures: [{code, what, evidence}], notable: "..."}` and a
short `results/<batch>/grades.md` summary. Graders are independent agents given this file, the
cases and the results; the developer spot-checks them, and a grade the spot-check changes says so.
