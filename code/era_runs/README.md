# Era-run driver scripts (provenance)

These are the scripts that produced the match files in `data/matches/` (one or more per era run:
`*_run.py` scans, `*_classify.py` / `*_finalize.py` classification, `*_periodic.py` periodic-comet
passages, and helpers).  They contain the hand encodings of the observations used in each era run.
They are released as provenance: they were run in the original working directory, import modules
and read files by paths of that workspace, and are not runnable from this repository without
editing those paths.  The machine-readable observation lists are the `positions_used` column of
each match file; the hand-coded positional counts used by the rule grade are in
`data/derived/positional_counts.csv`.
