# ENS (Exponential Neighborhood Search), de Haddadi (2021)

Pré-requisito: [00-base.md](00-base.md). Código: `src/ens/ens.c`.

---

## Em uma frase

O ENS é uma versão **enxuta** do ILS: usa **só** a ideia das peças + TSP. A cada iteração, corta a melhor ordem em peças, deixa o solver de TSP rearranjar e orientar as peças, e fica com o resultado se for melhor.

---

## Por que existe

No ILS, Haddadi viu que a vizinhança de peças (`Submatrices_Moving`) sozinha já era muito poderosa. Então o ENS joga fora a inserção, a perturbação de custos e o 2-opt, e fica só com ela.

O nome "exponencial" vem do **tamanho do espaço de busca** (p!·2ᵖ arranjos). Veja [00-base.md, seção 3](00-base.md#3-ideia-2-blocos-de-colunas-submatrizes).

---

## O algoritmo

```
1. Monte W (todas as distâncias).
2. Solução inicial: um tour do solver sobre W.   -> melhor = esta
3. Repita até acabar as iterações (padrão 500) ou o tempo:
     a) Parta da MELHOR solução.
     b) Corte em p peças (cortes aleatórios).
     c) Monte um TSP de 2p+1 cidades.
     d) Resolva com o solver.
     e) Decodifique o tour em uma nova ordem de colunas.
     f) Se tem menos blocos que a melhor, substitua.
```

Só isso.

---

## Passo a passo com desenho

Suponha n = 12 colunas e p = 3 peças. A ordem atual:

```
posição:   1  2  3 | 4  5  6  7 | 8  9 10 11 12
peça:        A      |     B      |      C
```

**Cidades do TSP** (7 no total):

```
0        = depósito (coluna de zeros)
A_esq    = coluna 1      A_dir = coluna 3
B_esq    = coluna 4      B_dir = coluna 7
C_esq    = coluna 8      C_dir = coluna 12
```

Só as pontas entram. As colunas 2, 5, 6, 9, 10, 11 (as do meio) ficam escondidas dentro das peças.

**Aresta obrigatória:** A_esq—A_dir, B_esq—B_dir, C_esq—C_dir. O tour não pode separar as pontas de uma peça.

**O solver devolve**, por exemplo: `0 → C_dir → C_esq → A_esq → A_dir → B_esq → B_dir → 0`.

**Decodificando:**
* `C_dir → C_esq`: entrou pela direita, então a peça C vem **invertida**;
* `A_esq → A_dir`: A vem **normal**;
* `B_esq → B_dir`: B vem **normal**.

Nova ordem: `12 11 10 9 8 | 1 2 3 | 4 5 6 7`.

---

## Como os cortes são escolhidos

### No artigo

* Iterações pares: corta nas **p−1 emendas de maior distância** (as piores).
* Iterações ímpares: cortes **aleatórios**.

Isso é para não ficar repetindo a mesma vizinhança.

### No código (`src/ens/ens.c`)

**Sempre aleatório.** O código sorteia os pontos de corte e produz peças de tamanho aleatório, de média ≈ 10 colunas (`RATIO = 10`). Nunca usa a regra determinística.

---

## Quantas peças: p é fixo

| fonte | p |
|---|---|
| artigo (recomendação, §3.3) | n/10 |
| **código** | **n/10** (`RATIO = 10`; o código publicado no GitHub usava `RATIO = 5`, ver [04-ens-ils-conformidade.md](04-ens-ils-conformidade.md)) |

**Não há adaptação.** O valor de p é o mesmo em todas as iterações. O que muda é **onde** ficam os cortes. (O ILS, ao contrário, reduz p ao longo das iterações.)

---

## Divergências entre o código e o artigo

Os experimentos da tese usam o **código**, então vale conhecer (detalhes e justificativas em [04-ens-ils-conformidade.md](04-ens-ils-conformidade.md)):

| aspecto | artigo | código |
|---|---|---|
| regra de corte | pares: piores emendas; ímpares: aleatório | **sempre aleatório** |
| p | n/10 | n/10 (igual) |
| peso da aresta obrigatória | −M (exemplo: 200) | −M = **−1000**, fixo |
| tour inicial dado ao solver | não detalhado | **nenhum**: o solver começa do zero |

O último ponto tem uma consequência: como o solver recomeça do zero, o tour que ele acha pode ser **pior** que a solução atual. Nesse caso o resultado é simplesmente descartado (só se aceita se for estritamente menor).

---

## Detalhes do código

* `nbcol = n / RATIO` é o número de peças.
* O sorteio dos cortes atribui um número aleatório a cada posição, pega os maiores e ordena. As posições 1 e n sempre são pontas.
* A matriz `small` guarda só as colunas das pontas, mais a coluna de zeros.
* **Validação:** depois de resolver, confere-se se as pontas de cada peça continuam vizinhas. Se alguma aresta obrigatória foi quebrada, o tour é rejeitado (contado em `invalid_tours`).
* No fim, o resultado é validado: é uma permutação? A contagem de blocos bate com a recontagem sobre a matriz original?

> **Importante:** a lógica de busca no arquivo é a do autor original. Ela foi adaptada só para aceitar LKH, usar sementes determinísticas e escrever JSON. Não deve ser "corrigida".

---

## Custos

| item | custo |
|---|---|
| construir W e resolver o TSP inicial | O(m·n²) tempo, **O(n²) memória** |
| cada iteração | TSP de 2p+1 cidades + O(p²·m) para as distâncias |

A memória O(n²) é a mesma limitação do ILS.

---

## Pontos fortes e fracos

**Fortes**
* Simples: um único mecanismo.
* O TSP é pequeno (2p+1 cidades), então cada iteração é rápida.
* Alcance **global**: qualquer peça pode ir para qualquer lugar.

**Fracos**
* O **interior das peças fica congelado**. Se duas colunas vizinhas dentro de uma peça estão em ordem ruim, essa iteração não tem como consertar. Só um corte diferente na próxima iteração pode expor essa parte.
* Precisa de W inteira, O(n²) de memória.
* p fixo: nenhuma adaptação.
* Descida pura: só aceita melhoria estrita.
