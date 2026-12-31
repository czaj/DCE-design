# Row keys: text for the documentation

## CHANGELOG

Under "Fixed" of the version after 0.6.0. Results can change for large designs; see the numbers.

- **The search no longer takes two different choice tasks for the same one.** The search
  recognises a repeated task (and the mirror image of one) by a number computed from its levels.
  Until 0.6.0 that number was a hash value with weights below 2^20, which two different tasks
  shared about once in ten million pairs. A move that would have created a task with the hash
  value of another row of the design was then left out as if it repeated that row. It never
  admitted a repeated task; the search only missed moves that it was allowed to make. The number
  is now exact (`dd_rowkeys`: the task read as a number in a mixed radix; two such numbers in one
  complex value above 2^51 possible tasks), so two tasks have the same key only if they are the
  same task. The same keys serve the row exchange, the exhaustive method and `dd_dups`.
  Found by the Python port of the search, which compares rows by exact codes.
  How much it mattered: in 60,000 looks at a column of designs with 18 to 24 rows no collision
  occurred, and all 84 searches of the comparison set of `tests/bench_speed.m` and the seven of
  its timing set return the same designs as before, bit for bit. For 60 rows in 15 columns one
  look in about 530 met a collision. Of 24 searches of that size (4 starts, 60 rounds, seeds 1 to
  24) all met some (1 to 92 looks of about 8,400), 7 took another path, 6 of these returned the
  same design and 1 another one (objective 0.14% higher than that of the old search; which of
  the two is better is chance). Designs of
  that size made with 0.6.0 are valid and as good; a search repeated with the same seed can
  return another design of the same quality.
- **A design with a single design column is searched.** Without the table of all tasks the
  local search computed no row of such a design and made no move (found by the Python port).
  The case needs level frequencies with room, where the row exchange made up for it in
  `dce_design`; `Method = 'swap'` returned the start.
- Self-test: the keys are exact (20,000 random tasks, also for keys of two numbers); the pair of
  tasks that shared a hash value until 0.6.0 is no longer taken for a repeat in the row exchange;
  the local search of the case in which the collision was found makes the 377 moves of the
  Python search with exact row codes (387 with the old hash); a design with one column is searched.

## README

No change of the options or of the files table. In "How the search works" (or SPEC, "Repeated
tasks"), one sentence:

A task counts as repeated when it equals another task of the design, or its mirror image (the
same task with two interchangeable alternatives exchanged). The comparison is exact.

## SPEC

No new fields. Note that can appear in `notes`, for specifications with more than about 5e30
possible choice tasks (more than fifty columns of four levels): "With this many possible choice
tasks a task is recognised by two hash values and not by an exact number. ..." The search then
leaves out a move with a probability of about 1e-15 per pair of tasks; it never admits a repeated
task.

## AGENTS

- Nothing to do differently. A design generated with 0.6.0 for 60 or more rows can differ from
  the design that the same specification and seed give now; both are valid, and neither is
  better by construction. Do not regenerate fielded designs for this reason.
- For agents that change the search: row keys (`C.hashW`, `C.mirrorW`, `dd_rowkeys`) may be
  compared for equality only (`==`, `~=`, `dd_iskey`). They can be complex numbers, so never sort
  them, never use `ismember`, `unique`, `<` or `max` on them, and turn a column of keys with `.'`,
  not with `'`.
- No new error identifiers.
