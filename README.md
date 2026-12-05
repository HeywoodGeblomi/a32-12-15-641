# A(32,12,15): a verified 641-word constant-weight code

`best641.txt` holds 641 binary words of length 32, each with exactly 15 ones and pairwise Hamming distance at least 12. Equivalently, it is 641 subsets of size 15 from a 32-element set, where any two subsets share at most 9 elements. This shows A(32,12,15) ≥ 641.

## Format
There is one word per line, written as 8 hexadecimal digits. The most significant bit is coordinate 31. This is the same hex encoding Brouwer's code files use; they add a `$BASE=16` header, which `verify.py` accepts but does not require.
sha256 of `best641.txt`: `d52fd13fa26ee5eb3b2fa9ea934960e0b23e7e1fb75558e09a4824e10aa5de39`

## Verify
```
python3 verify.py best641.txt
# file=best641.txt words=641 min_distance=12 max_overlap=9 weights_all_15=True distinct=True -> PASS

python3 verify.py best641.txt --emit-bits > best641.bits.txt
```
`verify.py` is a standalone pure-Python checker that shares no code with the search programs. It checks length, weight, distinctness, and every pairwise distance. `--emit-bits` writes one 32-character 0/1 string per line (MSB first) to stdout, and sends the PASS/FAIL summary to stderr so the output file holds only the 641 words.

## Context
- As of 2026-12-05, Brouwer's table of constant-weight codes lists A(32,12,15) as 640 to 2511. The 640 is `a32.12.15.640H`, due to Allen.
- `best641.txt` shares 593 words with `a32.12.15.640H`: 47 of its words were removed and 48 added.
- No claim of novelty or priority is made.

## Method
1. An exhaustive scan of all C(32,15) = 565,722,720 weight-15 words built candidate pools. The pools were filtered by conflict count against one of three references, depending on the phase:
   - phase 1: `a32.12.15.640H`
   - phase 2: one of our 641s
   - phases 3–4: a 572-word weight-15 layer of a coset of a 10-dimensional linear code (described below)
2. A seeded iterated local search then looked for the largest conflict-free set in each pool. Fifteen of 22 runs reached 641, and none reached 642.
   - Phase-4 runs got no 640 input. They still reached distinct 641s that share 610–613 words with `best641.txt` and 585–587 words with `a32.12.15.640H`.
3. A bit-swap tabu search over all of J(32,15) was run at a fixed 642 words, with two seeds. Its fewest conflicting pairs were 4 for one seed and 10 for the other. Tabu was much weaker than the pool-restricted local search here: it could not rebuild a valid 641 from the 640 plus one word.

## Not improved beyond 641
Computed exhaustively; the scripts and logs are in `certs/`:
- The code is maximal: no weight-15 word can be added to it (`certs/scan_best641.log`, where the conflicts=0 count is 0).
- No exchange of up to 4 words out and one more in exists (`certs/exchange_r4_best641.log`). This says nothing about larger exchanges; the 640 is also small-exchange optimal, yet it was improved by exchanges of about 46–48 words.
- These facts concern this specific code only. They are not an upper bound on A(32,12,15).

Further observations:
- The automorphism group of this code, and of `a32.12.15.640H`, is trivial (computed with nauty).
- Exact search over codes invariant under the order-93 group x ↦ 5^k·x + b (mod 31), with point 31 fixed, gives at most 558 words.

## Structure, and why 642 is hard (heuristic)
Every code found, 640H included, has the same shape:
- The 555–558 words that avoid coordinate 18 lie in a single coset of a 10-dimensional linear code on the other 31 coordinates.
- The largest weight-15 layer of any such coset has exactly 572 words (computed exactly over all 2^21 cosets).
- On top of that layer sit 83–86 "patch" words through coordinate 18.

Within this "coset layer + coordinate-18 patch" family, every search route stalled at 641. Reaching 642 probably needs a different base structure rather than more local search around this one. The one prescribed-symmetry search tried (order 93) tops out at 558. Nothing here bounds the true value of A(32,12,15).

## Reproducing the certificates
```
gcc -O3 -march=native -fopenmp -o scan certs/scan.c
./scan best641.txt 4 scan_le4.txt > scan.log     # ~20 s on 8 cores
python3 certs/exchange_cert.py best641.txt scan_le4.txt 4
```
