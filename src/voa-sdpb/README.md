# voa-sdpb

The SDPB child process of the search modules: one process per precision, which reads a polynomial matrix program
(JSON) on stdin, solves it with SDPB, and writes the result on stdout, one JSON line per request. The modules start
and supervise it; it is not meant to be run by hand, except as a start-up check:

    echo '{"op":"hello"}' | voa-sdpb --precision 128

See `doc/architecture.md`, "The SDPB child process".
