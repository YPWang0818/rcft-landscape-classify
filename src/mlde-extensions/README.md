# mlde-extensions (scan mode)

The first scan stage. For every candidate vector it computes Ξ P(a) to depth 30 with the Virasoro multiplicities,
which the later stages use. On a sample of each result (`sample_first`, `sample_every`) it checks this independently
against the MLDE extension and the S transformation: these check Ξ, which the whole space shares. A mismatch is a
bug and blocks the merge; it is never an exclusion. Vectors outside the sample get their rows from Ξ P with the
status `not_sampled`. See Part I (MLDE extension).

    mlde-extensions --db db/bootstrap_data.db --defaults src/mlde-extensions/defaults.yaml [--owner NAME] [--once]

`voa-admin mlde vectors --c C --points FILE < record` does the same for a list of vectors.
