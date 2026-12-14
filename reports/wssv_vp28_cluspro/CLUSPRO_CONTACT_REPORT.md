# ClusPro 1487233 — VP28 trimer + GTP-locked PmRab7

Same input files as the HDOCK run. `model.000` is the balanced score, `.002` electrostatic, `.004` hydrophobic, `.006` van der Waals plus electrostatics. Rank 00 is the largest cluster in that mode. This download does not include cluster member counts.
A touch is a heavy-atom distance of 4.5 Å or less. ClusPro hydrogens were ignored. Rab7 pLDDT is taken from `pmrab7_gtp_core_clean.pdb`.

| mode | rank | loop127 min | loop touched | DEDE min | DEDE touched | G113 | Q114 | outer 8 | Switch I | Switch II | contact pLDDT |
|:-----|-----:|------------:|:-------------|---------:|:-------------|-----:|-----:|--------:|:---------|:----------|-------------:|
| balanced | 0 | 19.34 | — | 18.08 | — | 3.38 | 2.81 | 1/8 | I41,A39,G42,K38,Y37,Q36 | S72,R69,Q71,F70 | 81.4 |
| balanced | 1 | 20.04 | — | 18.38 | — | 3.47 | 2.80 | 1/8 | I41,G42,A39,Y37,K38 | S72,R69,F70,Q71 | 80.9 |
| balanced | 2 | 20.19 | — | 18.74 | — | 3.45 | 2.60 | 1/8 | I41,G42,A39,Y37 | S72,R69,F70,Q71 | 78.9 |
| balanced | 3 | 12.11 | — | 19.27 | — | 54.54 | 54.09 | 0/8 | K38,A39,N35,Q36,Y37,I41,T40 | R69,F70 | 91.4 |
| balanced | 4 | 12.91 | — | 16.98 | — | 54.82 | 54.18 | 0/8 | K38,N35,A39,Q36,Y37,T40,I41 | R69,F70 | 92.1 |
| balanced | 5 | 2.78 | K131A:2.78 | 2.66 | D164A:2.66,E167A:2.72 | 15.60 | 15.81 | 3/8 | — | — | 85.1 |
| balanced | 6 | 2.58 | K131B:2.58 | 2.67 | D164B:2.72,E167B:2.67 | 16.12 | 15.99 | 3/8 | — | — | 85.7 |
| balanced | 7 | 2.59 | K131A:2.59 | 3.24 | D164A:3.24,E167A:3.29,T170A:3.54 | 13.66 | 11.19 | 4/8 | — | — | 84.8 |
| balanced | 8 | 2.63 | K131B:2.63 | 3.31 | D164B:3.43,E167B:3.31,T170B:3.47 | 15.19 | 15.15 | 4/8 | I41,G42 | S72 | 84.7 |
| balanced | 9 | 2.59 | K131C:2.59 | 3.30 | D164C:3.34,E167C:3.30,T170C:3.90 | 13.94 | 10.96 | 4/8 | — | — | 85.2 |
| electrostatic | 0 | 2.95 | K131A:2.95 | 2.75 | D164A:2.75 | 14.58 | 14.57 | 2/8 | — | — | 88.8 |
| hydrophobic | 0 | 16.57 | — | 23.04 | — | 59.04 | 58.32 | 0/8 | I41,Y37,A39 | R69,F70 | 82.8 |
| vdw_elec | 0 | 2.61 | S129C:2.61,K131C:2.61 | 2.65 | D164C:3.09,D166C:3.00,E167C:2.65 | 29.12 | 27.37 | 5/8 | — | — | 91.5 |

## Densest VP28 contacts

- balanced rank 0: E109C(28),P180B(20),Q114C(19),A182B(19),A148B(15). Soft Switch II: S72,R69,E68,L73,Q71.
- balanced rank 1: P180C(29),A182C(24),E109A(20),Q114A(15),I181C(14). Soft Switch II: S72,R69,E68,L73,Q71.
- balanced rank 2: A182A(29),P180A(28),Q114B(17),I181A(15),T184A(10). Soft Switch II: S72,R69,E68,L73,Q71.
- balanced rank 3: T32B(55),T34C(54),V33B(50),V33A(33),T34B(32). Soft Switch II: E68,R69.
- balanced rank 4: T32A(53),V33A(50),T34B(48),T34C(28),V33C(28). Soft Switch II: E68,R69.
- balanced rank 5: P55C(31),T68C(27),L189C(25),D73C(24),K142C(22). Soft Switch II: none.
- balanced rank 6: P55A(32),P145A(29),L189A(25),K142A(23),T68A(23). Soft Switch II: none.
- balanced rank 7: A185C(24),V70C(24),S71C(23),T68C(23),P145C(22). Soft Switch II: none.
- balanced rank 8: P145A(38),S71A(38),V70A(25),T68A(23),R83A(22). Soft Switch II: S72.
- balanced rank 9: P145B(29),T68B(27),A185B(25),V70B(24),S71B(22). Soft Switch II: none.
- electrostatic rank 0: R53C(40),T201A(35),D73C(25),P55C(25),L189C(16). Soft Switch II: none.
- hydrophobic rank 0: V33B(39),V33C(25),V33A(24),T34A(14),T32B(14). Soft Switch II: R69,E68.
- vdw_elec rank 0: D75B(29),E165C(23),D73B(23),D42C(19),E167C(16). Soft Switch II: E68.

## Reading

The three largest balanced clusters put Rab7 on G113–Q114, 18–20 Å away from both screened patches, and they use Switch I and Switch II. That is the same strip HDOCK repeated.

Balanced clusters 5–9, the largest electrostatic cluster, and the van der Waals cluster touch K131 and the acidic patch together. They mostly do not use either switch. Van der Waals is the first pose to reach S129 and D166 as well.

Balanced clusters 3–4 and the hydrophobic winner sit on T32–V34, the cut end where the transmembrane stalk was removed. That site is a truncation edge.

ClusPro does not choose the loop over the acidic patch. When it hits that face, it hits both. The switch face, which is the biologically expected Rab7 contact, lands on G113–Q114.
