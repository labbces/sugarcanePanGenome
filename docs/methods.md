# Reproducibility notes

## Study design

The November 6 dissertation (sections 3.1–3.9) describes five Saccharum assemblies in Pan_1. LA-Purple and Np-X represent the two major ancestral lineages. Np-X had fewer contigs than AP85-441. AP85-441, KK3 and R570 complete the panel. Pan_C adds Erianthus fulvus and E. rufipilus. For data acquisition, match Table 1 to the releases in Zhang et al. (2018, 2022), Shearman et al. (2022), Miao et al. (2021), Kui et al. (2023) and the R570 and LA-Purple source records. The historical AP85-441 preparation references GCA_003544955.1. Confirm the final assembly version, annotation release, sequence identifiers, usage permissions and file hashes before rerunning. A complete accession manifest is outstanding.

Minigraph-Cactus 2.6.13 ran under Singularity 3.11.2 with --permissiveContigFilter 0. LA-Purple supplied variant coordinates. The experimental 2.8.1 job used a different coordinate reference. Its settings cannot establish the final command. The chromosome 1 view used ODGI 0.9.4. Panacus growth plots were exploratory.

## Segment counting

|Panel|Hard|Soft including hard|Shell|Cloud|
|---|---:|---:|---:|---:|
|pan1|5|4–5|2–3|1|
|panc|7|5–7|2–4|1|

Count each S length once. Repeated visits, strands and haplotypes of a sample count once per segment. Np-XR and LA-PurpleR are merged with the corresponding names without R. Zero visits are reported separately. These are absolute thresholds. Requiring 90% would leave only hard-core in both panels.

Use the sample spellings in [the fixture](../examples/input/mini.gfa), plus Eri_fulvus and Eri_rufipilus for panc. Unsequenced segments require LN:i. Use --help for each command. A missing sample error can indicate a truncated file or mismatched names. The teaching parser checks S and W membership only. It ignores links, offsets and other record types. It cannot validate graph topology or infer copy number.

Processing time scales with input characters and output cells. Memory scales with segment and sample memberships plus the longest line. The thesis graphs exceed 67 million segments each. For production, stage sorted unique segment/sample pairs on disk and merge with sorted lengths. Budget temporary storage for the expanded walks and sorting. Benchmark on a chromosome before sizing a cluster run. No production resource benchmark is available.

## Checking saved summaries

```sh
python3 scripts/merge_references.py bases_por_genotipo.tsv jaccard_pares.tsv
python3 scripts/compare_go.py dados_limpos.tsv
```

These optional commands use precomputed study exports, excluded from this repository. The first reads genotipo and bases_distintas_no_grafo plus genotipo_A, genotipo_B, bases_intersecao and bases_uniao. It checks A + B − intersection against each reported union before merging reference labels. Genotypes share bases, so their percentages can sum above 100. Jaccard similarity is intersection divided by union, which does not establish ancestry.

The second uses the [example schema](../examples/input/go.tsv). PANNZER2 supplied annotations. The comparison pools distinct GO.ID values with nominal weightFisher below 0.05 across samples and categories, retaining biological process (BP) and cellular component (CC). Molecular function (MF) lacked comparable coverage. Weight and classic columns coincided in the inspected export. Recover the topGO invocation before naming the algorithm. These are exploratory scores without a multiple-testing correction in this comparison.

## What was checked

|Target|Evidence|Remaining uncertainty|
|---|---|---|
|Table 2|Archived exclusive classes sum to 1,592,768,320 and 1,711,262,485 bp|Raw walks unavailable. Pan_1 edge count differs between the table and the L tally|
|Table 3|All 12 sample lengths reproduced from stored totals and intersections|No independent walk recount|
|Table 4 and Fig. 3|10% overlap specified|Upstream findgenes_2.py returns the first overlap, even 1 of 100 bases. Verify coordinate conversion, interval union and tie policy|
|Table 5|4,618 cleaned rows give 273 shared, 337 Pan_1 only and 315 Pan_C only|Does not rerun annotation or enrichment|
|Table 6|Bru1 mapped in R570|Recover the exact gene-to-orthogroup join|

An orthogroup specific to one species may contain several proteins. The 90,015 species-specific groups in the OrthoFinder summary should not be labelled singletons.

## References

- Nascimento, G. C. (2026). *Rumo ao Desvendamento do Pan-Genoma da Cana-de-Açúcar*. CENA/USP.
- Hickey et al. (2024). Pangenome graph construction from genome alignments with Minigraph-Cactus. Nature Biotechnology 42, 663–673.
- Emms and Kelly (2019). OrthoFinder. Genome Biology 20, 238.
- Törönen and Holm (2022). PANNZER. Protein Science 31, 118–128.
