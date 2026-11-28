# ILS (Iterated Local Search), de Haddadi (2021)

Pré-requisito: [00-base.md](00-base.md). Código: `src/ils/ils.cpp`.

---

## Em uma frase

O ILS **melhora a ordem das colunas movendo uma coluna de cada vez**. Quando não consegue mais melhorar, dá um **chacoalhão** e tenta de novo. De vez em quando usa também a ideia das peças + TSP para dar um salto grande.

---

## O ciclo geral

```
1. Monte W (todas as distâncias entre colunas).
2. Solução inicial: um tour do Linkern sobre W.
3. Repita NBITER vezes:
     a) Best_Insertion      -> melhora movendo uma coluna por vez
     b) Submatrices_Moving  -> salto grande (peças + TSP)
     c) Atualize a melhor solução, se melhorou
     d) Perturbação         -> chacoalhão
```

Três ferramentas aparecem: **inserção** (passo pequeno), **peças + TSP** (passo grande) e **perturbação** (sair de buracos).

---

## Ferramenta 1: Best_Insertion (passo pequeno)

**Ideia:** pegue uma coluna, tire do lugar dela e coloque em outro lugar da ordem. Se o número de blocos cair, aceite.

```
antes:   1 2 3 4 5         (tira a coluna 2)
depois:  1 3 4 2 5         (coloca entre 4 e 5)
```

### Como saber se melhorou sem recontar tudo

Recontar a matriz inteira a cada tentativa seria caro. Existe um atalho que usa só W, com custo constante, chamado **δ-avaliação**.

Para uma coluna *j* entre as vizinhas *j−1* e *j+1*:

```
δ = W[j−1][j] + W[j][j+1] − W[j−1][j+1]
```

Ler assim: "quanto a coluna *j* custa na posição atual". O número de blocos que *j* gera ali é δ/2.

Se tirarmos *j* e a colocarmos entre *k−1* e *k*, o ganho é:

```
Δ = δ(posição atual) − δ(nova posição)       e o total de blocos cai Δ/2
```

Se Δ > 0, a troca vale a pena. Cada avaliação custa O(1), isto é, só quatro ou seis consultas em W.

### Exemplo conferido

No exemplo de [00-base.md](00-base.md), a coluna 2 está entre 1 e 3:

* δ atual = W[1][2] + W[2][3] − W[1][3] = 2 + 2 − 2 = **2**.

Colocando a coluna 2 entre a 4 e o fim (depósito):

* δ novo = W[4][2] + W[2][dep] − W[4][dep] = 1 + 2 − 3 = **0**.

Ganho Δ = 2, ou seja, **1 bloco a menos**. A ordem 1 3 4 2 tem 4 blocos, contra 5 da original.

### Como a busca é feita

* Testa cada coluna contra cada posição: ~n² tentativas, cada uma O(1).
* Usa **primeira melhoria**: ao achar um movimento bom, aplica e recomeça a varredura.
* Termina quando nenhum movimento melhora. Está num mínimo local.

---

## Ferramenta 2: Submatrices_Moving (passo grande)

É a ideia de peças da [seção 3 de 00-base.md](00-base.md#3-ideia-2-blocos-de-colunas-submatrizes).

1. Olhe a distância entre cada par de colunas **vizinhas** na ordem atual.
2. Os pares com **maior distância** são as "emendas ruins", as que mais geram blocos. Escolha as **p emendas piores** e corte ali.
3. Você ficou com p+1 peças. Monte o TSP de 2p+1 cidades (as pontas de cada peça + o depósito).
4. O solver acha a melhor ordem e orientação das peças.

No ILS essa escolha das emendas é **determinística**: sempre as p piores.

### Valor de p no código

O artigo trata p como parâmetro. O código do repositório muda p com o tempo:

| iterações | p |
|---|---|
| 0 a 5 | n/5 |
| 6 a 11 | n/10 |
| 12 em diante | n/20 |

Ou seja, começa com peças pequenas (muitas) e termina com peças grandes (poucas).

### Aresta obrigatória

As duas pontas de uma peça precisam ficar juntas. O artigo dá peso −M (muito negativo) a essa aresta. O código usa um truque equivalente que evita números negativos (peso 0 na aresta obrigatória, e uma constante grande somada às outras).

---

## Ferramenta 3: Perturbação (o chacoalhão)

Quando a busca local trava, precisamos sair do buraco. Em vez de trocar colunas aleatoriamente, o ILS **mexe nos custos**:

1. Cria uma **W′**, cópia de W com ruído: cada distância, com probabilidade φ, sobe ou desce V unidades.
2. Aplica **2-opt** usando W′. O 2-opt escolhe dois pontos da ordem e **inverte todo o trecho** entre eles.
3. A solução resultante é "diferente", mas não aleatória: ela foi melhorada segundo uma versão levemente errada do problema.
4. Volta para a busca local com a W **verdadeira**, que arruma o que for possível.

Parâmetros do artigo: V = 1 e φ = 0,2 para matrizes com 2% de 1s; V = 2 e φ = 0,2 para 5%.

### De onde parte o chacoalhão

Alterna: iteração par parte da **melhor** solução; iteração ímpar parte da **atual**. Assim balanceia:
* intensificar (mexer perto do melhor);
* diversificar (explorar a partir de onde a busca parou).

---

## Aceitação de soluções

O resultado do TSP só é aceito se o número de blocos for **estritamente menor**. Se o solver devolver um tour que quebrou alguma aresta obrigatória, ele é descartado e contado em `invalid_tours`.

---

## Custos

| item | custo |
|---|---|
| construir W | O(m·n²) |
| memória | **O(n²)** (W inteira, mais uma cópia W′ por iteração) |
| Best_Insertion | O(n²) por varredura |
| TSP de Submatrices_Moving | o grosso do tempo |

O O(n²) de memória é a **grande limitação**: não funciona em instâncias com dezenas de milhares de colunas.

---

## Resumo em uma tabela

| etapa | o que faz | tamanho do passo |
|---|---|---|
| Best_Insertion | move uma coluna | pequeno |
| Submatrices_Moving | reordena/inverte peças via TSP | grande |
| Perturbação | ruído em W + 2-opt | médio, para sair de buracos |

O artigo também propôs `2_Best_Insertion` (mover duas colunas juntas), mas descartou: uma só iteração levou mais de 7000 s em uma instância.
