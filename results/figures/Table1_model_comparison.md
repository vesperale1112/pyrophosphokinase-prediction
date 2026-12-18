# Table 1. Comprehensive Benchmark of 7 Primary Protein Conformation Prediction Models on *E. coli* HPPK

| Model | Paradigm | MSA | Resolution | N | Best / Med Pocket RMSD to 3IP0 (Å) | Boot (N=100) Best RMSD (Å) | Strict Open Hit Rate | Boot (N=100) Hit Rate (%) | Rigid Top-1 Hits | RMSD (Aff.) | Rigid Best-of-9 Hits | RMSD (Mode) | Flex ASN55+ARG92 Top-1 Rescue | Time / Frame (GPU) | Open Hits / min |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| AlphaFold3 | Static Diffusion (Apo) | Yes | all-atom | 25 | 0.67 / 0.78 | N/A (n=25) | 100.0% (25/25) | N/A (n=25) | 0/10 | 4.00 (-7.55) | 5/10 | 0.86 (M2) | 4/5 (0.82 Å) | N/A
(AF Server) | N/A |
| BioEmu2 (Static) | Template-free Static | Yes | all-atom | 25 | 0.87 / 1.27 | N/A (n=25) | 100.0% (25/25) | N/A (n=25) | 1/10 | 1.59 (-7.56) | 4/10 | 0.68 (M4) | 3/5 (1.22 Å) | 30.16 s
(T4 (15 GB)) | 1.99 |
| BioEmu2 (Eq.) | All-atom Diff. Eq. | Yes | all-atom | 500 | 0.95 / 1.95 | 1.07 ± 0.10 | 43.2% (216/500) | 43.5 ± 4.8 | 0/10 | 3.67 (-7.45) | 1/10 | 0.85 (M7) | 0/5 (4.08 Å) | 6.85 s
(L4 (22 GB)) | 3.78 |
| ATMOS | SSM Trajectory (AF3 init) | Yes | all-atom | 500 | 0.86 / 2.15 | 0.99 ± 0.13 | 29.8% (149/500) | 30.0 ± 4.4 | 0/10 | 4.08 (-7.26) | 1/10 | 1.74 (M8) | 1/5 (1.32 Å) | 2.39 s
(RTX 4070L (8 GB)) | 7.47 |
| AF-Cluster | MSA Clustering + AF2 | Yes | all-atom | 100 | 1.42 / 4.24 | 1.42 ± 0.00 | 6.0% (6/100) | 6.0 ± 0.0 | 0/10 | 3.57 (-7.69) | 0/10 | 2.09 (M5) | 0/5 (2.23 Å) | 24.06 s
(T4 (15 GB)) | 0.15 |
| IDPFold2 | MSA-free Flow + MoE | No | CA + CG2ALL | 500 | 1.89 / 3.97 | 2.07 ± 0.12 | 0.2% (1/500) | 0.2 ± 0.4 | 0/10 | 3.94 (-6.52) | 0/10 | 2.94 (M2) | 0/5 (3.97 Å) | 18.55 s
(T4 (15 GB)) | 0.006 |
| AlphaFlow | AF2-MD Flow Matching | Yes | all-atom | 200 | 1.39 / 2.44 | 1.53 ± 0.14 | 12.5% (25/200) | 12.7 ± 2.2 | 1/10 | 1.21 (-6.42) | 2/10 | 0.97 (M2) | 0/5 (3.89 Å) | 0.72 s
(2× A100 (40 GB)) | 10.47 |

**Reference Controls (excluded from 7-model ranking):**
- **3IP0 (Holo positive control):** Pocket Heavy RMSD = 0.00 Å; Buried Cavity Vol = 208 Å³; Rigid Vina Redock Top-1 = **0.60 Å** (-8.20 kcal/mol, 2/2 π-stack, 6 H-bonds); Flex Top-1 = **0.33 Å** (-8.56 kcal/mol).
- **1HKA (Apo negative control):** Pocket Heavy RMSD to 3IP0 = 4.64 Å; Buried Cavity Vol = 76 Å³; Rigid Vina Top-1 = **5.07 Å** (-6.11 kcal/mol, 0 H-bonds); Flex Top-1 = **4.99 Å** (-6.61 kcal/mol).
- **Strict Open-Pocket Hit Criterion:** Global Cα RMSD to 3IP0 ≤ 5.0 Å, Core-Aligned Pocket Heavy RMSD to 3IP0 ≤ 2.0 Å, and HHS steric clashes ≤ 2.
- **Rigid & Flex Docking:** Rigid Vina evaluated 10 selected receptors per model (70 + 2 controls = 72 total). Flex (`A:55,A:92`) evaluated 5 unbiased pre-selected receptors per model (`sel01` + `sel04–sel07`, 35 + 2 controls = 37 total). Affinity units: kcal/mol.
