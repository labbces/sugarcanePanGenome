# Pan-genoma da cana-de-açúcar

[English](README.md) · [Tutorial em português](docs/tutorial.pt-BR.md) · [Métodos e limites em inglês](docs/methods.md)

**Que trechos de DNA diferentes canas compartilham?** A cana fornece açúcar e etanol. Os híbridos modernos carregam várias cópias de cromossomos de linhagens ancestrais distintas. Um trecho ausente em uma referência pode estar presente em outra variedade. Um grafo permite representar essas alternativas e medir o compartilhamento.

## Por que compartilho este projeto?

Durante meu mestrado em Bioinformática no CENA/USP, tive dificuldade para ligar a ideia de pan-genoma às linhas de um arquivo de grafo. Na escala da cana, até conferir uma contagem podia consumir muitas horas de processamento.

Compartilho os métodos e exemplos para que estudantes, pesquisadores e pessoas curiosas possam verificar as contas à mão antes de lidar com grandes volumes de dados. Espero ajudar na formação de bioinformatas e incentivar pesquisas reproduzíveis em genômica comparativa e de espécies poliploides.

## Primeira execução

Na raiz do projeto, use Python 3.10 ou posterior. Os novos comandos usam apenas a biblioteca padrão. Os exemplos cabem em um computador pessoal.

```sh
python3 scripts/classify_segments.py examples/input/mini.gfa --panel pan1
python3 scripts/compare_go.py examples/input/go.tsv
python3 -m unittest discover -s tests -v
```

Confira a [matriz](examples/expected_output/matrix.tsv) e os [termos](examples/expected_output/go.tsv). O segmento 2 aparece em quatro amostras. Os dois conjuntos funcionais compartilham um identificador. Os dados são sintéticos.

Em [scripts](scripts/) estão as ferramentas novas. [examples](examples/) reúne entradas e saídas, [tests](tests/) contém os testes e [docs](docs/) explica a interpretação. A reconstrução cobre classificação, união de referências e comparação de termos GO exportados. Construção do grafo, projeção e testes de enriquecimento continuam separados. O script institucional de genes usa uma regra de sobreposição diferente da dissertação.

## Créditos

Cite Gustavo Carvalho do Nascimento, *Rumo ao Desvendamento do Pan-Genoma da Cana-de-Açúcar*, dissertação, CENA/USP, 2026, e a revisão de código utilizada. Orientação de Diego Mauricio Riaño-Pachón. Agradecimentos ao LabBCES e à CAPES PROEX. As contribuições anteriores mantêm a atribuição no Git. A revisão consultada não continha licença. Confirme as condições de reutilização com os titulares.
