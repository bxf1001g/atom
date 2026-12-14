# VP28 trimer + PmRab7 + GTP — switch contact check

Source: `fold_vp28_trimer_pmrab7_gtp.zip` (AlphaFold Server job `VP28_trimer_PmRab7_GTP`, seed 1267175638).
Chains A, B, C are the VP28 ectodomain, residues 32–201. Chain D is full shrimp PmRab7 (205 aa). Chain E is GTP. Chain F is Mg²⁺.
Canonical VP28 numbers below are the model residue plus 31.

A switch lands on G113–Q114 only when its heavy atoms come within 4.5 Å of G113 or Q114 on the same VP28 chain. The strip survives only when both Switch I (35–42) and Switch II (69–72) land on that chain and the VP28–Rab7 chain-pair ipTM is at least 0.60. That ipTM bar is the one already used on the apo complex. These coordinates were read for contacts only. They were not used as a docking receptor.

## Confidence

| model | ranking score | pTM | ipTM | VP28 pTM | Rab7 pTM | VP28–Rab7 ipTM | min PAE VP28–Rab7 (Å) | Rab7–GTP ipTM | Rab7–GTP PAE (Å) |
|------:|--------------:|----:|-----:|---------:|---------:|---------------:|----------------------:|--------------:|-----------------:|
| 0 | 0.37 | 0.36 | 0.32 | 0.68 | 0.79 | 0.07–0.08 | 24.0 | 0.93 | 1.15 |
| 1 | 0.37 | 0.36 | 0.31 | 0.67 | 0.79 | 0.07–0.09 | 24.3 | 0.93 | 1.10 |
| 2 | 0.36 | 0.36 | 0.31 | 0.67 | 0.79 | 0.07–0.08 | 26.1 | 0.92 | 1.20 |
| 3 | 0.35 | 0.34 | 0.30 | 0.67 | 0.79 | 0.06–0.07 | 28.4 | 0.94 | 1.08 |
| 4 | 0.35 | 0.35 | 0.31 | 0.67 | 0.79 | 0.07 | 28.6 | 0.93 | 1.13 |

GTP is in the Rab7 pocket in every sample. Rab7–Mg ipTM is 0.93–0.94, Mg sits 1.9 Å from GTP, and GTP sits 2.5–2.7 Å from Switch I. The protein–protein interface is a different story. Every VP28–Rab7 pair ipTM is 0.06–0.09, and the minimum PAE is 24–29 Å. An ipTM below 0.6 is a failed interface. This is the same failure class as the apo complex (`fold_vp28_trimer_pmrab7.zip`, ipTM 0.16, pair ipTM 0.07–0.09, min PAE 21–26 Å).

The VP28 template search again used PDB `5HLJ` (VP24), not the VP28 crystal `2ED6`. Rab7 was templated on `1VG0`.

## Did the switches land on G113–Q114?

| model | Switch I → strip | Switch II → strip | both ≤ 4.5 Å | nearest Switch I | nearest Switch II | strip survives |
|------:|-----------------:|------------------:|:------------:|:-----------------|:------------------|:--------------:|
| 0 | 2.65 Å (A G113) | 3.40 Å (A G113) | yes | A G113 2.65, A P180 2.80 | C A148 2.96, A N115 3.31, A G113 3.40 | no |
| 1 | 19.43 Å | 20.67 Å | no | C R53 2.48 | C N51 2.16 | no |
| 2 | 11.01 Å | 6.31 Å | no | C K147 2.58 | C K147 3.98 | no |
| 3 | 36.04 Å | 34.91 Å | no | A D95 20.50 | A P145 23.97 | no |
| 4 | 38.64 Å | 45.77 Å | no | B E165 2.63, B S129 2.95 | C S129 5.76 | no |

Only model 0 puts both switches on the strip. The atoms that make that contact are I41 (Switch I, 2.65 Å, pLDDT 51) and F70 (Switch II, 3.40 Å, pLDDT 44). G113 and Q114 themselves are pLDDT 48–50 on every chain. Q114 is also touched by Rab7 K6 (2.74 Å, pLDDT 51), which is the N-terminus, not the switch. So the one close sample is a low-confidence loop against a low-confidence loop, in a placement whose pair PAE is 24 Å.

The other four models do not repeat it. Model 2 brings Rab7 R79, not a switch, to 4.48 Å of G113, while the switches sit on the 144–150 loop. Model 4 puts Switch I Q36 (pLDDT 55) on S129 (2.95 Å, pLDDT 81) and E165 (2.63 Å, pLDDT 80). Switch II stays 5.8 Å or farther from that face, and G113 is 39 Å away. Models 1 and 3 put the switches on neither candidate site.

Loop127 and DEDE stay far in the top model (T135 20.7 Å, T170 28.0 Å). No model brings K131, D164, D166, or E167 inside 4.5 Å.

## Switch confidence did not survive the complex

In the GTP-only Rab7 model, Switch I mean pLDDT was 90.0 and Switch II was 67.8. In this complex those means are 61–64 and 38–42. R69 is 36–39 in every sample. GTP is still bound, but the switch face that the docking poses were using is not folded here.

## Membrane direction

The same pre-registered membrane rule was applied to these five samples. Model 0, the only geometric hit on G113, fails it: the stalk-to-tail angle is 88.4°. The one sample that passes (model 1, 127.5°, both anchors free) places the switches on R53 and N51, not on G113–Q114 and not on the loop or DEDE.

## Conclusion

G113–Q114 does not survive this job. Zero of five models have both switches on that strip and a VP28–Rab7 ipTM of at least 0.60. The single close geometry is an untrusted sample, and the five models do not agree with each other. This zip does not justify a third docking box, and it does not pick the loop or DEDE either. The ranked site is still a hypothesis that a binding experiment would have to decide.
