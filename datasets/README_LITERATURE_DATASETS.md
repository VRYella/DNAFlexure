# Literature-derived DNA sequence examples for DNAflexure

These datasets replace synthetic teaching examples for scientifically grounded demonstrations. They are divided by experimental context and evidence type. See `LITERATURE_DATASET_MANIFEST.csv` before analysis.

## CAP primary-kink variants
`CAP_primary_kink_variants.fasta` contains the 11-nt sequence context printed in Chen et al. (2006), with the base at position 6 varied among T/C/A/G. The paper reports a sharper protein-bound kink for T6-G7 and C6-G7 (roll about 42°, twist about 16°) than for A6-G7 and G6-G7 (roll about 20°, twist about 17°). These are crystallographic geometries in CAP-bound complexes, not naked-DNA bending constants or affinity measurements. The group FASTAs are matched sequence variants, not biological replicates.

## p53 CWWG variants
`p53_CWWG_decamer_sites.fasta` contains the Con1, Con2 and Con3 decameric sequences reported in Beno et al. (2011). The article reports relatively low cooperativity for CATG-containing Con1, while CTAG (Con2) and CAAG (Con3) showed measurable affinity only when embedded in two contiguous half-sites and bound as tetramers with high cooperativity. Do not simplify this into a generic high-affinity/low-affinity label: affinity depends on construct context and oligomeric state.

`p53_CWWG_triplicate_cyclization_constructs.fasta` contains three tandem repeats of each reported decamer. Beno et al. explicitly state that three repeats of the decameric half-site were used in the cyclization experiments. These are sequence constructs, not independent biological replicates.

## Stretching motif constructs
`stretching_published_motif_constructs_94nt.fasta` provides 94-nt single-strand representations reconstructed from repeat-motif labels in Bomble & Case (2008), Table 5. Their reported stretching rigidities were obtained using all-atom normal-mode analysis and elastic-rod theory: poly(dA):poly(dT), 1899 pN; d(GACT), 1489 pN; d(CGG), 1397 pN. The sequence strings are reconstructed from the published motif notation because the exact oligo strings are not printed in the accessible article body. These are computationally estimated whole-fragment stretching rigidities in pN, not the local dinucleotide force constants in DNAflexure's legacy `stiffness` table (pN/Å).

## Important use restrictions
- These are published sequence motifs/variants, not biological replicate cohorts. Do not use the app's replicate-level p-values or confidence intervals as inferential evidence for these sets. Use profile overlays, descriptive distributions and sequence logos only.
- A protein-bound kink angle, free-DNA intrinsic curvature, DNase-I cleavage propensity, nucleosome rotational preference, torsional flexibility and axial stretch modulus are different physical/biological quantities.
- All sequence coordinates are supplied 5′→3′ for one strand; complementary strands are implicit Watson–Crick complements unless the paper specifies a chemically modified duplex.

## p53 relative-affinity constructs
`p53_high_affinity_GGG_GGG.fasta` and `p53_lower_affinity_GGG_TA8_GGG.fasta` reproduce the oligonucleotide sequences shown in Supplementary Table S1 of Vyas et al. (2017). The reported dimer-equivalent specific tetramer Kd values are 6 ± 1 nM and 37 ± 4 nM, respectively. The lower Kd construct therefore has higher apparent affinity in that defined EMSA/model context. The constructs differ in spacer architecture (zero spacer versus eight TA repeats) and length; they are not matched equal-length sequence replicates. Compare their whole-sequence descriptor summaries descriptively, not by positional alignment or inferential tests.
