# Cinco percursos por oito bases

O DNA armazena informação com quatro letras, A, C, G e T. Um gene é uma região usada para produzir algo funcional, como um RNA. Cromossomos organizam o DNA. O genoma é o conjunto do material genético de um organismo. Uma referência é uma sequência escolhida para localizar regiões.

Haplótipo é uma combinação de variantes herdadas juntas em uma cópia cromossômica. Plantas poliploides têm mais de dois conjuntos de cromossomos. Versões diferentes na mesma posição produzem heterozigosidade. A cana reúne múltiplos conjuntos com ancestrais de espécies diferentes. A diversidade genética inclui trocas de uma letra e variantes estruturais maiores, como inserções, deleções e inversões.

Um pan-genoma representa as sequências observadas em uma coleção. Imagine um mapa ferroviário. Cada estação (nó) guarda um trecho de DNA, cada ligação (aresta) permite uma transição e o percurso ordenado forma uma sequência. Uma referência linear segue apenas uma rota.

## Leia o [grafo sintético](../examples/input/mini.gfa)

Os nomes ilustram as convenções do programa. Todas as sequências são fictícias. Em GFA, S define um segmento, L liga extremidades orientadas e W registra um percurso. O segundo campo de W identifica a amostra, o terceiro indica o haplótipo e o sétimo lista os segmentos orientados. O sinal de menor indica leitura pelo complemento reverso. A orientação não altera a presença.

|Amostra|Percurso|DNA|
|---|---|---|
|AP85-441|1 2 3 4 5|ACGTTCGA|
|KK3|1 2 3 5|ACGTTGA|
|LA-Purple|1 2 5|ACGGA|
|Np-X|1 2 5|ACGGA|
|R570|1 5|ACGA|

Na raiz do repositório, execute

```sh
python3 scripts/classify_segments.py examples/input/mini.gfa --panel pan1
python3 scripts/compare_go.py examples/input/go.tsv
```

Na [matriz](../examples/expected_output/matrix.tsv), 1 significa pelo menos uma passagem da amostra. Os nós 1 e 5 ocorrem nas cinco amostras (hard-core). O nó 2 ocorre em quatro (soft-only), o 3 em duas (shell) e o 4 em uma (cloud). O soft-core cumulativo inclui hard-core e cobre 5 das 8 bases. Shell cobre 2 e cloud cobre 1. Somar novamente as 4 bases de hard-core inflaria o total.

Imagine mais duas amostras sem o nó 2. Ele continua presente em quatro, mas o limite agora é cinco. Passa a shell só pela mudança de amostragem.

Ortólogos são genes separados por um evento de especiação. Um ortogrupo reúne descendentes de um único gene do ancestral comum do grupo, inclusive possíveis duplicações. Enriquecimento funcional pergunta se uma descrição ocorre mais do que o esperado em um grupo de genes comparado a um conjunto de referência. A Gene Ontology (GO) atribui identificadores às descrições. O segundo comando compara termos já avaliados. O ID repetido conta uma vez e 0,05 fica fora do corte estrito. Os [totais](../examples/expected_output/go.tsv) indicam seleção estatística. Um termo ausente não prova perda da função biológica.

O exemplo omite montagem, alinhamento, estimativa de cópias e incertezas de anotação. O classificador guarda as associações distintas em memória. Use arquivos pequenos.
