# HDOCK top 10 — VP28 trimer + GTP-locked PmRab7

Receptor: 2ED6 chains A, B, C, residues 32–201. Ligand: GTP-locked PmRab7 chain R, residues 7–178.
A touch is a heavy-atom distance of 4.5 Å or less. Confidence is the HDOCK formula `1 / (1 + exp(0.02 * (score + 150)))` applied to the REMARK docking score. The archive stores the score, not a separate confidence field.
The REMARK RMSD is the ligand move from the starting position, not an error against a known complex.

| model | score | confidence | loop127 min Å | loop touched | DEDE min Å | DEDE touched | outer 8 | Switch I | Switch II | contact pLDDT |
|-----:|------:|-----------:|--------------:|:-------------|-----------:|:-------------|--------:|:---------|:----------|-------------:|
| 1 | -190.08 | 0.690 | 2.28 | K131B:2.28 | 2.34 | D164B:3.44,E167B:2.34 | 3/8 | I41,Q36,K38,G42 | R69,S72,F70 | 84.1 |
| 2 | -183.84 | 0.663 | 17.72 | — | 16.70 | — | 1/8 | — | S72 | 84.0 |
| 3 | -183.39 | 0.661 | 20.69 | — | 20.39 | — | 1/8 | I41 | F70,R69,Q71,S72 | 80.1 |
| 4 | -177.35 | 0.633 | 22.27 | — | 21.07 | — | 1/8 | I41,Q36,K38,T40,A39 | S72,R69,F70 | 86.6 |
| 5 | -175.75 | 0.626 | 20.06 | — | 17.05 | — | 1/8 | G42 | S72 | 84.5 |
| 6 | -174.80 | 0.622 | 20.52 | — | 16.63 | — | 1/8 | G42 | S72 | 84.5 |
| 7 | -173.52 | 0.615 | 17.09 | — | 16.10 | — | 1/8 | — | — | 93.6 |
| 8 | -173.36 | 0.615 | 20.54 | — | 20.11 | — | 1/8 | I41 | R69,F70,S72,Q71 | 79.3 |
| 9 | -172.80 | 0.612 | 2.02 | K131A:2.02 | 2.71 | D164A:2.71,E167A:3.60,T170A:2.79 | 4/8 | Q36,K38,Y37,N35,A39,I41 | R69,F70 | 91.3 |
| 10 | -172.58 | 0.611 | 21.72 | — | 22.67 | — | 0/8 | K38,I41,Q36,N35,G42,A39 | S72,F70,R69 | 86.4 |

## Contact strips

- Model 1: T68A(45),S71A(29),P145A(25),K147A(22),S162B(22). Soft Switch II residues in contact: R69,S72,L73.
- Model 2: Q114B(42),T184A(28),S152A(26),T111B(24),P180A(20). Soft Switch II residues in contact: S72,L73.
- Model 3: Q114A(39),P180B(26),P180C(25),L116A(25),S152C(23). Soft Switch II residues in contact: R69,Q71,S72,L73,E68.
- Model 4: Q114A(32),G178A(23),G113A(21),P180A(20),A179A(18). Soft Switch II residues in contact: S72,R69.
- Model 5: T111C(51),Q114C(44),N115C(20),E109C(19),V112C(13). Soft Switch II residues in contact: S72.
- Model 6: T111A(51),Q114A(42),V112A(20),E109A(19),N115A(18). Soft Switch II residues in contact: S72.
- Model 7: P180C(26),T184C(25),F149C(21),T117A(19),L116A(19). Soft Switch II residues in contact: none.
- Model 8: Q114B(38),P180A(26),S152A(26),L116B(24),P180C(19). Soft Switch II residues in contact: R69,S72,Q71,L73,E68.
- Model 9: P145C(33),T68C(28),S162A(25),T170A(15),K131A(13). Soft Switch II residues in contact: R69.
- Model 10: Q114C(35),Q114B(33),G178C(18),L116A(15),G178A(14). Soft Switch II residues in contact: S72,R69.

## Reading

Models 1 and 9 are the only poses that reach a screened patch, and each one touches both patches on the same VP28 chain. Model 1 reaches K131 plus D164/E167. Model 9 reaches K131 plus D164/E167/T170. N127, S129, D166, and T135 stay beyond 4.5 Å in every model.

The other eight models stay 16–23 Å away from both patches. G113 is the outer residue they share, and the heavy contacts pile up on Q114, T111, and the C-terminus near residue 180.

No model reaches HDOCK's 0.7 confidence line. The best score is −190.08, confidence 0.690. The ten poses do not agree on one site. Contacting Rab7 residues have mean pLDDT 79–94, so the interfaces use the confident core, with Switch II's softer residues often included but not alone.
