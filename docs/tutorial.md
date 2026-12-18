# Five paths through eight bases

DNA stores information using four letters, A, C, G and T. A gene is a region used to make a functional product such as an RNA. Chromosomes package DNA. A genome is the complete genetic material of an organism. A reference is a chosen sequence used to locate features.

A haplotype is a combination of variants carried together on one chromosome copy. Polyploid plants have more than two chromosome sets. Different versions at the same position produce heterozygosity. Sugarcane combines multiple sets with ancestry from different species. Genetic diversity includes both single-letter changes and larger structural variants such as insertions, deletions or inversions.

A pangenome represents the sequences observed across a collection. Think of a railway map. Each station (node) holds a DNA segment, each connection (edge) permits a transition, and an ordered route (walk) spells a sequence. A single linear reference follows just one route.

## Read the [synthetic graph](../examples/input/mini.gfa)

The names illustrate the software's sample conventions. No sequence here was measured in a plant. In GFA, S defines a segment, L connects oriented ends and W records a walk. The second W field names the sample, the third identifies its haplotype and the seventh lists oriented segments. A less-than sign means reverse traversal, which reads the reverse complement of the DNA. Orientation does not change presence.

```mermaid
flowchart LR
 A["1 • AC"] --> B["2 • G"]
 B --> C["3 • TT"]
 C --> D["4 • C"]
 D --> E["5 • GA"]
 A --> E
 B --> E
 C --> E
```

|Sample|Walk|DNA|
|---|---|---|
|AP85-441|1 2 3 4 5|ACGTTCGA|
|KK3|1 2 3 5|ACGTTGA|
|LA-Purple|1 2 5|ACGGA|
|Np-X|1 2 5|ACGGA|
|R570|1 5|ACGA|

From the repository root, run

```sh
python3 scripts/classify_segments.py examples/input/mini.gfa --panel pan1
python3 scripts/compare_go.py examples/input/go.tsv
```

A 1 in a sample column means at least one visit. Read [the matrix](../examples/expected_output/matrix.tsv) across each row. Nodes 1 and 5 occur in all five samples (hard-core). Node 2 occurs in four (soft-only), node 3 in two (shell), node 4 in one (cloud). Cumulative soft-core includes hard-core. It covers 5 of 8 bases. Shell covers 2 and cloud 1. Counting the 4 hard-core bases again would inflate the total.

Try adding two samples that skip node 2. Its count stays four, but the seven-sample cutoff is five, so it becomes shell. A change in category can reflect sampling alone.

Orthologs are genes separated by a speciation event. An orthogroup contains descendants of a single ancestral gene at the group's common ancestor, including possible duplications. Functional enrichment asks whether a description occurs more often in a selected gene set than expected against a background. Gene Ontology (GO) assigns identifiers to descriptions. The second command compares previously scored terms. The repeated ID counts once and 0.05 fails a strict cutoff. [Expected counts](../examples/expected_output/go.tsv) describe statistical selections. A missing term does not establish a missing biological function.

This miniature skips assembly, alignment, copy-number estimation and uncertainty in annotation. The classifier holds all visits as distinct sample memberships in memory. Keep this exercise small.
