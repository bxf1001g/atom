# Membrane-direction filter

Rule, fixed before looking at the scores:

- The viral-membrane axis runs from the VP28 trimer center toward the centroid of Thr32 on chains A, B, and C.
- The host-membrane axis runs from the Rab7 center toward Ser178.
- **PASS:** angle between those axes is at least 120°, Thr32 is more than 4.5 Å from Rab7, and Rab7 residues 174–178 are more than 4.5 Å from VP28.
- **WARN:** angle is 90–120° and both anchors are free.
- **FAIL:** angle is below 90°, or either anchor is within 4.5 Å of the partner.

Hydrogens added by ClusPro were ignored. HDOCK models 1–10 and the ClusPro cluster centers were scored.

## Result

| Site | PASS | WARN | FAIL |
|:-----|-----:|-----:|-----:|
| G113–Q114 | 0 | 6 | 5 |
| Loop and DEDE together | 1 | 1 | 7 |
| Cut stalk (Thr32) | 0 | 0 | 3 |

The only strict pass is ClusPro electrostatic rank 00: angle 139.8°, both anchors free, and it touches K131 and D164 together.

The three largest ClusPro balanced clusters are the G113–Q114 poses. Their angles are 117.9°, 115.1°, and 113.3°, with both anchors free, so they are WARN rather than PASS. Most HDOCK poses on that same strip fail: the Rab7 tail points the same way as the VP28 stalk, or the tail is buried.

The loop-plus-DEDE clusters usually bury Rab7 residues 174–178 against VP28 (about 2.5 Å), so the prenyl tail cannot reach a membrane.

Full rows: `membrane_filter.csv`.
