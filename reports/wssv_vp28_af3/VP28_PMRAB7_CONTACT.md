# VP28 trimer + PmRab7 — patch contact check

Source: `fold_vp28_trimer_pmrab7.zip` (AlphaFold Server job `VP28_trimer_PmRab7`, seed 578245255).
Chains A, B, C are VP28 ectodomain 32–201. Chain D is shrimp PmRab7 `ABB70064.1`.
Canonical VP28 numbers below are model residue + 31.

## Confidence

| model | ranking score | pTM | ipTM | VP28–Rab7 ipTM | min PAE VP28–Rab7 (Å) |
|------:|--------------:|----:|-----:|---------------:|----------------------:|
| 0 | 0.24 | 0.31 | 0.16 | 0.07–0.08 | 23.3 |
| 1 | 0.23 | 0.32 | 0.15 | 0.08–0.09 | 20.7 |
| 2 | 0.23 | 0.32 | 0.15 | 0.08–0.09 | 21.6 |
| 3 | 0.22 | 0.30 | 0.14 | 0.07 | 25.8 |
| 4 | 0.21 | 0.31 | 0.15 | 0.08 | 23.6 |

An ipTM below 0.6 is a failed interface. Every sample is in that range. Individual folds are only moderate (VP28 chain pTM 0.65–0.66, Rab7 0.69–0.70). The VP28 template search used PDB `5HLJ` (VP24), not the VP28 crystal `2ED6`. Rab7 was templated on `1VG0`.

## Closest heavy atom of Rab7 to each screened patch

A real grab is a heavy-atom distance of about 4 Å or less.

| model | loop127 closest | DEDE closest |
|------:|:----------------|:-------------|
| 0 | A T135, 17.99 Å | A T170, 8.84 Å |
| 1 | A T135, 12.62 Å | A T170, 9.64 Å |
| 2 | C T135, 11.03 Å | A T170, 12.28 Å |
| 3 | B T135, 24.20 Å | B T170, 22.64 Å |
| 4 | A T135, 21.69 Å | C T170, 14.56 Å |

N127, S129, and K131 stay farther than T135. D164, D166, and E167 stay farther than T170. In model 0, E167 is 14.68 Å away and D164 is 17.83 Å away.

## Where the poses actually touch

The atoms that do come within 4 Å are on a different strip of VP28, and those residues have low pLDDT (often 25–50). The five models do not agree on the same VP28 residues. Recurring neighbors are around G113–Q114–N115 and, in some samples, the C-terminal tail near residue 180. On the Rab7 side, residues around Y37, I41, R69, and F70 reappear; that is the switch region of Rab7, but the VP28 partner does not converge.

## Conclusion

PmRab7 does not grab `patch_A_loop127` or `patch_B_DEDE` in this prediction. The complex placement itself is not reliable, so this zip cannot decide which screened patch is the receptor site.
