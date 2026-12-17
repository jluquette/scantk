# scantk hc development log

Decisions made while developing `scantk hc`, especially ones taken without
waiting for review. Each entry: the question, options, the choice and why, and
how to undo it.

## 2026-12-17

**Full exactness sets must finish within about an hour.** The first Lodato full
set (three 1 Mb regions, 12 samples) needed ~2.5 h per one-pass region. Replaced
with six 200 kb regions (the three quick regions plus 25.0, 35.0, 45.0 Mb).
Undo: edit `REGIONS_FULL` in `tests/exact/sets/lodato_b37.conf`.

**Forced-downsampling set as a permanent negative control.** With SCAN2's
settings the downsampler rarely draws random numbers, so the normal sets don't
exercise per-engine random state. `hg38_downsample` sets
`--max-reads-per-alignment-start 3`; a build that shares random state between
engines fails all of its comparisons.

**No idle-machine timing for S3.** One pass over the reads is expected to cost
about the same as two separate runs (input decoding is a small share);
measured timing is deferred to S5.
