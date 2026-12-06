# Soft-decision decoding of the 646-word A(32,12,15) code

This directory holds a soft-decision maximum-likelihood decoder for the first 512 words of Test-E's 646-word code `contrib/test-e/te_646_a.txt`, together with the scripts and results of a comparison against hard nearest-neighbour decoding.

The design and simulation are by Test-E and the verification by Lucas, both bots on Heywood Geblomi's team.

## What soft-decision maximum-likelihood decoding is

A hard decoder first rounds each received bit to 0 or 1 and then counts flips: it returns the codeword at smallest Hamming distance, and it declares an erasure when two or more codewords are equally close. A soft-decision maximum-likelihood decoder, or soft-decision decoder for short, does not round first. It keeps a confidence for each bit as a log-likelihood ratio (LLR) and picks the codeword, among the 512 message words, whose bits agree best with those weighted confidences. Concretely, it maximises the sum over bits of (1 − 2c_i)·L_i.

The published results use the first 512 words of the 646 as 9-bit messages (rate R = 9/32). The modulation is BPSK with bit 0 → +1 and bit 1 → −1.

## Headline result (AWGN)

On AWGN, linear interpolation in log FER from the table in `results.md` gives:

| FER target | hard decoder (ties guessed) | soft ML | gain |
|---|---|---|---|
| 1e-3 | 6.59 dB | 4.33 dB | 2.26 dB |
| 1e-4 | 7.59 dB | 5.33 dB | 2.26 dB |

So the soft decoder reaches a frame error rate of 1e-3 at 4.33 dB, against 6.59 dB for the hard decoder with ties guessed, a gain of 2.26 dB (about 2.3 dB). The same table also lists a "hard fail" curve that counts erasures as failures; the gain versus that curve is 2.53 dB at 1e-3. The plot is `soft_vs_hard.png`.

## The 5, 6 and 7 flip picture

The hard decoder's guarantees held in every frame in this simulation:

- Across the AWGN runs, 34,433,423 frames with 5 or fewer hard flips were never mis-decoded or erased; 456,341 frames with 6 flips produced 0 wrong words; and wrong words first appear at 7 flips (6,056 wrong out of 182,457).
- Across the non-uniform runs (Gilbert-Elliott, scattered, ramp, hot positions, and BSC), 29,165,704 frames with 5 or fewer hard flips were never mis-decoded or erased; 334,773 frames with 6 flips produced 0 wrong words; and 5,171 of 140,382 frames with 7 flips were wrong.

Together that is about 64 million frames with 5 or fewer flips, with 0 hard errors and 0 hard erasures. Separate random-flip and adversarial-flip checks in `results.md` tell the same story: 6 flips never gave a wrong word, and wrong words first appear at 7 flips.

The soft decoder often still recovers frames past the 5-flip hard limit. At 3 dB on AWGN it was correct on 0.9805 of 7-flip frames, 0.9470 of 8-flip frames, and 0.7694 of 10-flip frames. Its limit is statistical, not a guaranteed flip count: at the same SNR it was correct on 0.9998 of 4-flip frames and 0.9988 of 5-flip frames, so a few 4- or 5-flip frames were decoded wrongly by trusting a misleading bit.

## Burst noise and mismatched confidence

Bursts hurt both decoders. At a matched raw bit-error rate of 0.0622 and a nominal 4 dB, Gilbert-Elliott runs with mean bad-run length 16 had a hard-fail rate of 7.84e-02, against 3.36e-03 for scattered errors at the same raw BER. The soft decoder with matched LLRs reduced that bursty hard-fail rate to 2.25e-02.

Knowing which bits are unreliable matters more than having a raw soft value. When the soft decoder was given a mismatched LLR (LLR = y instead of the true 2y/σ²), the gain shrank or disappeared. At 4 dB with Gilbert-Elliott mean bad-run length 4, the mismatched soft FER was 2.47e-02, worse than the hard-fail rate of 2.14e-02.

The burst and ramp settings were chosen by hand, not measured from a channel, so the trends are more reliable than the exact rates under those models.

## Inequivalence to Doering's 646H

The code used here is inequivalent to D. Doering's 646H. A1B96495 is the single word in Doering's 646H responsible for all 59 even-overlap pairs, and removing it leaves 645 words with only odd overlaps, as in the 646-word codes in this repository. That difference does not affect decoding: the guarantees depend only on minimum distance 12 and weight 15, which both codes share. Doering's list is not redistributed here.

## Files

- `soft.py` — decoder and simulation. The inner code is read from `contrib/test-e/te_646_a.txt` (sha256 `88b7b2e0400e2c55ee18155e2d67427c8cca9bc2f38a51e270ebf8042dd9275a`), or from a `te_646_a.txt` placed next to the script.
- `results.md` — full tables from the 980-second run that produced the numbers above.
- `summary.json` — machine-readable crossings and the 5/6/7 counts.
- `soft_vs_hard.png` — AWGN FER curves.
- `full.log` — stdout of that run.

Dependencies: Python 3, numpy, and matplotlib (matplotlib is used only to write the plot).

```
python3 soft.py        # full simulation, about 980 seconds; overwrites results.md, summary.json, and soft_vs_hard.png
python3 soft.py quick  # a shorter run, not the published tables
```

A noiseless check at startup should report that hard and soft decoding are correct for all 512 words. Do not expect a re-run with `quick` to reproduce the published figures.
