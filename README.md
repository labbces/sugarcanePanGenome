# sugarcanePanGenome
Sugarcane pangenome with Cactus-minigraph

[Português brasileiro](README.pt-BR.md) · [Start with five DNA strings](docs/tutorial.md) · [Evidence and limitations](docs/methods.md)

**Which stretches of DNA do different sugarcanes share?** Sugarcane supplies sugar and ethanol. Modern hybrids carry several chromosome copies from different ancestral lineages. A sequence missing from a single reference may still occur in another cultivar. A graph lets us follow both alternatives and measure how often each occurs in a panel of assemblies.

## Why am I sharing this project?

During my MSc in Bioinformatics at CENA, University of São Paulo, I struggled to connect the idea of a pangenome to the rows in a graph file. At the scale of sugarcane, even checking a count could take a large amount of computing time.

I am sharing the methods and teaching examples so that students, researchers and curious readers can check the arithmetic by hand before working with large datasets. I hope these materials help new bioinformaticians reproduce analyses and ask their own questions about comparative genomics and polyploid crops.

## From samples to evidence

```mermaid
flowchart TD
 A[Genome assemblies] --> B[Minigraph-Cactus graph]
 B --> C[Distinct samples per segment]
 C --> D[Presence matrix and classes]
 C --> E[Pairwise sharing reports]
 E --> F[Reference unions]
 G[Gene annotations] --> H[Functional analysis]
 H --> I[Exported GO scores]
 I --> J[Distinct terms per panel]
```

This is a partial reconstruction. The new commands cover segment classification, union checks and comparison of exported functional results. Graph construction, gene projection and enrichment tests require separate workflows. See [methods](docs/methods.md) before interpreting results.

## Quick start

Use Python 3.10 or later from the project root. The new commands use only the standard library. A laptop is sufficient for the examples.

```sh
python3 scripts/classify_segments.py examples/input/mini.gfa --panel pan1
python3 scripts/compare_go.py examples/input/go.tsv
python3 -m unittest discover -s tests -v
```

Compare the printed tables with [matrix.tsv](examples/expected_output/matrix.tsv) and [go.tsv](examples/expected_output/go.tsv). Segment 2 occurs in four samples. The example GO sets share one identifier. All example observations are artificial.

The [scripts](scripts/) directory holds the new tools, [examples](examples/) contains fixtures, [tests](tests/) checks the outputs and [docs](docs/) explains them. The existing upstream gene script remains separate. Its overlap rule differs from the thesis.

## Credit and citation

Gustavo Carvalho do Nascimento, *Rumo ao Desvendamento do Pan-Genoma da Cana-de-Açúcar*, MSc dissertation, CENA/USP, 2026. Advisor Diego Mauricio Riaño-Pachón. Thanks to LabBCES and CAPES PROEX. Cite the dissertation and identify the code revision used. Historical contributions retain their Git attribution. See [references](docs/methods.md).

No license file was present at the reviewed upstream revision. This contribution assigns no license. Confirm reuse terms with the rights holders.
