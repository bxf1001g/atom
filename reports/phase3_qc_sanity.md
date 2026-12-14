# Phase 3 QC Sanity (post mave_qc_clean)

- Datasets total: **163**
- qc_pass: **42**
- excluded pathway/drug: **80**

## Tier counts (all datasets)

norm_tier
1    41
2    27
3    95

## Tier counts (qc_pass only)

norm_tier
1    23
2    19

- n_syn==0 among all: **35** / 163
- n_syn>0 among all: **128**
- mean n_syn (all): **239.7**
- auroc_ctrl==1.000 among qc_pass: **15** / 42
- auroc_ctrl median (qc_pass): **0.9954**

## Phenotype routing (all datasets)

assay_phenotype
pathway_marker         59
growth                 31
abundance_stability    28
activity               23
drug_sensitivity       21
other                   1

## qc_pass by head_phenotype

head_phenotype
abundance    24
activity      9
growth        8
other         1

## Exclusion reasons (top)

reason
excluded_phenotype:pathway_marker         59
excluded_phenotype:drug_sensitivity       21
insufficient_non_tautological_controls    14
too_few_validated_missense                 3
low_ctrl_auroc:0.635                       2
zero_or_degenerate_mad                     2
low_ctrl_auroc:0.521                       2
discrete_scores_lt_20                      1
low_ctrl_auroc:0.798                       1
low_ctrl_auroc:0.590                       1
low_ctrl_auroc:0.688                       1
low_ctrl_auroc:0.647                       1
low_ctrl_auroc:0.440                       1
low_ctrl_auroc:0.662                       1
low_ctrl_auroc:0.719                       1
low_ctrl_auroc:0.650                       1
low_ctrl_auroc:0.617                       1
low_ctrl_auroc:0.494                       1
low_ctrl_snr:1.416                         1
low_ctrl_auroc:0.473                       1

## Genes with ≥50 QC missense AA

   gene uniprot homology_cluster_id  fold    L  n_missense_qc  n_datasets_pass
     F9  P00740              P00740     4  461          42335                5
 CYP2C9  P11712              P11712    -1  490          12425                2
  BRCA2  P51587              P51587     1 3418           8662                4
    GCK  P35557              P35557     2  465           8528                1
   TP53  P04637              P04637     1  393           8478                2
  CHEK2  O96017              O96017     1  543           7924                1
    SRC  P12931              P12931    -1  536           4290                2
   PTEN  P60484              P60484     2  403           4088                1
  DDX3X  O00571              O00571     0  662           3861                1
   TPMT  P51580              P51580    -1  245           3640                1
  BRCA1  P38398              P38398     0 1863           3363                2
   FLNB  O75369              P21333     4 2602           1678                1
  EP300  Q09472              Q09472     2 2414           1571                1
  SATB2  Q9UPW6              Q9UPW6     3  733           1413                1
   TP63  Q9H3D4              Q9H3D4     3  680           1239                1
  SOX11  P35716              P35716     3  441           1238                1
   RAG2  P55895              P55895     1  527           1235                1
    VHL  P40337              P40337     1  213           1034                1
   CHD3  Q12873              Q12873     1 2000            989                1
  KDM5C  P41229              P41229     2 1560            947                1
  SETD2  Q9BYW2              Q9BYW2     1 2564            892                1
  SPTA1  P02549              P02549     0 2419            891                1
 FBXO11  Q86XK2              Q86XK2     3  927            852                1
   RERE  Q9P2R6              Q9P2R6     1 1566            745                1
SMARCA4  P51532              P51531     1 1647            600                1
   GLI3  P10071              P10071     1 1580            473                1
 VKORC1  P35270              P35270    -1  261            437                2
   TSC2  P49815              P49815     0 1807            128                1
   PAX6  P26367              P26367     1  422             76                1
  MECP2  P51608              P51608     3  486             57                1

- N genes ≥50: **30**
- N homology clusters: **30**

## Sanity checklist

1. Tier-1 fires: **23** qc_pass datasets
2. auroc not all 1.0: **27** qc_pass with auroc<0.999
3. pathway_marker excluded: **59**
4. drug_sensitivity excluded: **21**
5. F9 abundance_stability/activity (not other): see phenotype routing

### F9 routing
 dataset_id                                 raw_phenotype     assay_phenotype  qc_pass  norm_tier  n_syn reason
dataset0550       F9 protein heavy chain domain secretion abundance_stability     True          1    826     ok
dataset0551       F9 protein light chain domain secretion abundance_stability     True          1    826     ok
dataset0552 F9 trafficking and membrane anchoring ability abundance_stability     True          1    826     ok
dataset0553            F9-conserved motif γ-carboxylation            activity     True          1    826     ok
dataset0554        F9-specific Gla domain γ-carboxylation            activity     True          1    826     ok
