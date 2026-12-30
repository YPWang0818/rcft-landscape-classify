# polar-char-sdp (queue mode)

An independent search of one target: a depth-first search over the polar and constant coefficients of the
character table, with SDP bounds at the nodes, gluing, and an exact test at the leaves. It must find
the same vectors as `rh-polar-char-sdp`, but it is much slower; use it as a cross-check on selected targets
(`scripts/create-bootstrap-data-db.py --modules rh-polar-char-sdp,polar-char-sdp`). See Part I, Sec. 2.5.

    polar-char-sdp --db db/bootstrap_data.db --defaults src/polar-char-sdp/defaults.yaml [--owner NAME] [--once]

`voa-admin polar run --c C < record` runs it on one target without the queue.
