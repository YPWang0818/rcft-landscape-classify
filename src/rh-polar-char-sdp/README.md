# rh-polar-char-sdp (queue mode)

The bootstrap of one target (modular datum, c) by the Riemann–Hilbert method:

1. the exact fundamental matrix Ξ from S, with its certificate;
2. a certified box on the principal coordinates a, from SDP windows solved by `voa-sdpb` children;
3. the exact selection of every integer point of the box whose characters Ξ P(a) have integral, non-negative
   Virasoro multiplicities through q^30 and glue with every catalogue partner, one per orbit of Aut(datum).

See Part I, Sec. 2.5 and 2.6.

    rh-polar-char-sdp --db db/bootstrap_data.db --defaults src/rh-polar-char-sdp/defaults.yaml \
        [--set jobs=3] [--owner NAME] [--once]

Configuration: `defaults.yaml`. The queue, checkpoints and leases are described in `doc/architecture.md`, and how to
run it in `doc/RUNNING.md`. `voa-admin rh run --c C < record` runs the same search on one target without the queue.
