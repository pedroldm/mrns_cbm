# Métodos para Minimização de Blocos Consecutivos (CBM): ILS, ENS e MRNS

Este documento explica, de forma detalhada e didática, os três métodos tratados neste repositório e cada um de seus componentes:

* **ILS** (*Iterated Local Search*), de Haddadi (2021, *Computers & Operations Research* 131, 105273). Código em `src/ils/ils.cpp`.
* **ENS** (*Exponential Neighborhood Search*), de Haddadi (2021, *International Transactions in Operational Research*). Código em `src/ens/ens.c`.
* **MRNS** (*Mixed-Resolution Neighborhood Search*), o método proposto neste trabalho. Código em `src/mrns/`.

Como contexto, há também uma seção curta sobre o ILS de Soares et al. (2020, *Computers & Operations Research* 120, 104948). Os três artigos estão em `thesis/review/`.

> **Como o documento foi produzido.** Li os três artigos e os códigos citados acima. No MRNS, li todos os arquivos-fonte (`mrns.hpp`, `mrns.cpp`, `column_store.hpp`, `main.cpp`, os cabeçalhos de `src/lkh_common/`) e executei `make test` em `src/mrns`: **23 testes C++ e 12 testes de linha de comando passaram**. Não executei experimentos novos. Quando descrevo uma divergência entre o código e o artigo, ela vem da leitura dos dois textos. A revisão crítica do MRNS está na seção 7.

---

## Sumário

1. [O problema CBM](#1-o-problema-cbm)
2. [Ferramentas comuns aos métodos](#2-ferramentas-comuns-aos-métodos)
3. [Contexto: o ILS de Soares et al. (2020)](#3-contexto-o-ils-de-soares-et-al-2020)
4. [ILS de Haddadi (2021)](#4-ils-de-haddadi-2021)
5. [ENS: Exponential Neighborhood Search](#5-ens-exponential-neighborhood-search)
6. [MRNS: Mixed-Resolution Neighborhood Search](#6-mrns-mixed-resolution-neighborhood-search)
7. [Revisão crítica do código do MRNS](#7-revisão-crítica-do-código-do-mrns)
8. [Comparação entre os métodos](#8-comparação-entre-os-métodos)
9. [Glossário](#9-glossário)

---

## 1. O problema CBM

### 1.1 Definição

Seja **A** uma matriz binária com *m* linhas e *n* colunas. Em uma linha, um **1-bloco** é uma sequência máxima de 1s consecutivos. O **CBM** (*Consecutive Block Minimization*) pede uma permutação π das colunas que **minimize o número total de 1-blocos** da matriz A(π).

Exemplo (3 linhas × 4 colunas):

```
        col: 1 2 3 4
linha 1:     1 1 0 1     → blocos: [1 1] e [1]      = 2
linha 2:     1 0 1 1     → blocos: [1] e [1 1]      = 2
linha 3:     0 1 1 1     → blocos: [1 1 1]          = 1
                                           total   = 5
```

A permutação (1, 2, 4, 3) dá:

```
linha 1:     1 1 1 0     → 1 bloco
linha 2:     1 0 1 1     → 2 blocos
linha 3:     0 1 1 1     → 1 bloco
                           total = 4
```

Conferi por busca exaustiva que 4 é o ótimo para esta matriz.

### 1.2 Propriedade dos 1s consecutivos (C1P)

A matriz é **C1P** se existe uma permutação com **um único bloco por linha**, ou seja, se o ótimo do CBM é igual ao número de linhas. Decidir isso é polinomial (Fulkerson e Gross, 1965; Booth e Lueker, 1976). Na prática, matrizes reais quase nunca são C1P, e o CBM passa a ser um problema de otimização. Ele é NP-difícil (Kou, 1977). Haddadi (2021, ILS) mostra que continua NP-difícil mesmo para matrizes com no máximo dois 1s por linha e três por coluna.

### 1.3 Por que o CBM importa

Aparece em organização de arquivos com recuperação consecutiva, em minimização de descontinuidades na indústria de vidro, em mapeamento físico de DNA, em escalonamento e em compressão de matrizes enormes. O problema relacionado da "troca de ferramentas" (SSP) e o *gate matrix layout* têm estrutura parecida.

### 1.4 Formato das instâncias

O primeiro número do arquivo é *m* e o segundo é *n*. Depois, cada linha traz a quantidade de 1s da linha da matriz seguida dos índices (base 1) das colunas com 1. Todos os códigos do repositório leem esse formato.

---

## 2. Ferramentas comuns aos métodos

### 2.1 A redução CBM → TSP (Haddadi e Layouni, 2008)

Esta é a ideia central de ILS, ENS e MRNS.

**Passo 1: colunas fictícias.** Acrescenta-se uma coluna de zeros antes da primeira coluna e outra depois da última. No ILS, as colunas 0 e n+1 são ambas explícitas. No ENS e no MRNS, uma única coluna de zeros, o **depósito** (*depot*), representa as duas, porque o tour é um ciclo.

**Passo 2: distância de Hamming.** Para duas colunas *i* e *j*, a distância é o número de linhas em que elas diferem:

```
w_ij = Σ_linhas [ (1−a_ri)·a_rj + a_ri·(1−a_rj) ]  =  |{ r : a_ri ≠ a_rj }|
```

Em notação matricial, W = Bᵀ(U−B) + (U−B)ᵀB, onde U é a matriz só de 1s.

**Passo 3: por que isso conta blocos.** Considere uma linha e a sequência de seus valores com zeros nas duas pontas, por exemplo `0 1 1 0 1 0`. Cada bloco de 1s tem uma transição 0→1 na entrada e uma transição 1→0 na saída. Como a sequência começa e termina em 0, o número de transições 0→1 é igual ao de 1→0. A distância de Hamming entre colunas adjacentes conta, para essa linha, exatamente as transições entre as duas colunas. Então:

```
Σ (distância de Hamming entre colunas adjacentes, com zeros nas pontas)  =  2 × (nº de 1-blocos)
```

Isso é o **Teorema 2** do ILS: existe permutação com μ blocos se e somente se o TSP com a matriz W tem tour ótimo de comprimento 2μ.

No exemplo da seção 1.1, a permutação identidade tem soma de Hamming 10 = 2 × 5 (conferido por script). A matriz W, com a coluna 0 sendo a de zeros, é:

```
        0  1  2  3  4
   0 [  0  2  2  2  3 ]
   1 [  2  0  2  2  1 ]
   2 [  2  2  0  2  1 ]
   3 [  2  2  2  0  1 ]
   4 [  3  1  1  1  0 ]
```

(No exemplo, as colunas 1, 2, 3, 4 são as de A, e a linha/coluna 0 é a de zeros.)

**Propriedades de W** (Haddadi e Layouni, 2008): vale a desigualdade triangular, todo ciclo tem comprimento par, e se não há colunas idênticas todo w_ij ≥ 1.

**Consequência prática.** Qualquer solver de TSP resolve o CBM: Concorde (exato), Linkern (Lin–Kernighan encadeado) e LKH. O custo é construir W em O(m·n²) e armazená-la em O(n²). Isso é barato em instâncias com n de centenas ou poucos milhares, mas inviável em instâncias gigantes. Esse é o ponto de partida do MRNS (seção 6).

### 2.2 A δ-avaliação: custo O(1) de mover uma coluna

Para trocar uma coluna *b_j* de lugar, não é preciso recontar a matriz. Defina, para três colunas adjacentes:

```
δ(j−1, j, j+1) = w_{j−1,j} + w_{j,j+1} − w_{j−1,j+1}
```

Esse número é par, e **δ/2 é a contribuição da coluna *j* ao número de blocos** naquela vizinhança. Ele conta as ocorrências dos padrões `101` e `010` nas três colunas. O padrão `101` é um buraco, que é justamente o que o C1P proíbe. O padrão `010` é um bloco de tamanho 1 (com a hipótese de que cada linha tem pelo menos dois 1s).

Se removermos *j* de entre *j−1* e *j+1* e a inserirmos entre *k−1* e *k*, o ganho é:

```
Δ = δ(j−1, j, j+1) − δ(k−1, j, k)        e o número de blocos diminui de Δ/2
```

**Exemplo numérico** (matriz da seção 1.1, usando a W acima): a coluna 2 está entre 1 e 3, logo δ(1,2,3) = 2+2−2 = 2. Se a inserirmos entre a coluna 4 e o fim (coluna de zeros), δ(4,2,fim) = w42 + w2,fim − w4,fim = 1+2−3 = 0. Então Δ = 2 e o ganho é 1 bloco: a ordem (1,3,4,2) tem 4 blocos, contra 5 da identidade. Isto foi conferido por script.

Essa δ-avaliação aparece em Haddadi et al. (2015), no ILS de Soares et al. (2020) e no ILS de Haddadi (2021).

### 2.3 Solvers de TSP usados

* **Linkern** (Concorde): Lin–Kernighan encadeado, heurístico, aleatório (aceita semente).
* **LKH-3** (Helsgaun): Lin–Kernighan com vizinhanças de 5 arestas (`MOVE_TYPE = 5`), candidatos por α-proximidade (*ascent*), *patching*. Aceita `INITIAL_TOUR_FILE` (tour inicial), `FIXED_EDGES_SECTION` (arestas obrigatórias) e `TIME_LIMIT`.

Os parâmetros do LKH ficam centralizados em `src/lkh_common/lkh_params.h` (`MOVE_TYPE=5`, `PATCHING_C=3`, `PATCHING_A=2`).

### 2.4 Infraestrutura de reprodutibilidade (`src/lkh_common/`)

* `seed.h`: `cbm_derive_seed(seed, índice)` produz sementes determinísticas (SplitMix64) em [1, 2³¹−1], válidas para o `SEED` do LKH e para o `-s` do Linkern (onde 0 significaria "semente do relógio"). `cbm_rng` é um PRNG portátil. Assim, uma semente reproduz a execução inteira.
* `spawn.h`: `cbm_run` executa o solver com `posix_spawn`, sem shell, e devolve o status de saída real.

---

## 3. Contexto: o ILS de Soares et al. (2020)

Este é o primeiro ILS da literatura para CBM e o ponto de comparação do ILS de Haddadi. Seus componentes:

1. **Grafo de linhas (CBM graph).** Cada linha da matriz é um nó. Para cada coluna, adicionam-se arestas entre todos os pares de linhas que têm 1 naquela coluna. O peso da aresta é a frequência com que as duas linhas aparecem juntas.
2. **Solução inicial por BFS.** Faz-se uma busca em largura começando pelo nó de menor grau, visitando vizinhos em ordem decrescente de peso da aresta. O resultado é uma sequência de linhas φ.
3. **Sequenciamento guloso de colunas.** Percorre-se φ acumulando um conjunto R de linhas. Uma coluna é adicionada à permutação quando todas as suas linhas com 1 já estão em R. Isso vem de Becceneri et al. (2004).
4. **Busca local:** 2-opt (inverter um intervalo de colunas) e *agrupamento de 1-blocos* (Paiva e Carvalho, 2017), ambos avaliados pela δ-avaliação.
5. **Perturbação:** 2-swap em α/2 pares aleatórios de colunas.
6. **Aceitação:** só se a nova solução for estritamente melhor.

Soares et al. também apresentam um método exato por TSP (Concorde), que pela primeira vez mostrou ótimos para as instâncias de referência.

---

## 4. ILS de Haddadi (2021)

### 4.1 Ideia geral

Um ILS alterna **busca local** (descer até um mínimo local) e **perturbação** (sair do vale). Haddadi argumenta que boa parte dos trabalhos anteriores usa a redução ao TSP como caixa-preta, e propõe entender as **vizinhanças próprias do CBM**.

```
s₀ ← solução inicial
σ  ← busca_local(s₀)
repita
    s′ ← perturbação(σ)
    σ′ ← busca_local(s′)
    σ  ← critério_de_aceitação(σ, σ′)
até critério de parada
```

### 4.2 Resultados teóricos que motivam as vizinhanças

* **(3,2)-CBM é NP-difícil** (Teorema 1), por redução do problema do caminho hamiltoniano em grafos de grau máximo 3. A matriz é a transposta da matriz de incidência nó-aresta. Cada linha (aresta) tem dois 1s, e o número de blocos é 2m − k, onde k é o número de "2-uns" (linhas cujos dois 1s ficaram adjacentes). Um caminho hamiltoniano corresponde a k = n−1.
* **Condição necessária para C1P** (Teorema 3): se a matriz é C1P, existe permutação com δ(j−1,j,j+1) = 0 para todo trio adjacente. Essa condição não é suficiente, mas sugere uma busca local: movimentos que reduzem δ.
* **Versão para duas colunas** (Teorema 4, δ′): δ′(j−1,j,j+1,j+2) = w_{j−1,j} + w_{j,j+1} + w_{j+1,j+2} − w_{j−1,j+2}, que vale para matrizes com pelo menos três 1s por linha.

### 4.3 As três vizinhanças propostas

**(a) `Best_Insertion`: tamanho O(n²).** Remove uma coluna da posição *j* e a insere na posição *k*, se Δ > 0. Há n colunas e n+1 posições, e cada Δ custa O(1), logo uma varredura custa O(n²). É preciso tratar separadamente k < j (colunas intermediárias deslocam-se à direita) e k > j (deslocam-se à esquerda). O artigo usa **primeira melhoria**: ao achar um movimento com Δ > 0, aplica-o e recomeça a varredura.

**(b) `2_Best_Insertion`: tamanho O(n³).** Move duas colunas juntas (adjacentes ou não) para a melhor posição. Há cinco casos distintos. Na instância SCPA1, uma única iteração de busca local levou mais de 7000 s, e por isso o artigo **descarta** essa vizinhança.

**(c) `Submatrices_Moving`: vizinhança de grande escala.** É a mais importante, e a ideia que depois origina o ENS:

1. Calculam-se as distâncias entre colunas adjacentes (w_{π₁π₂}, w_{π₂π₃}, …).
2. Escolhem-se os **p pares adjacentes mais distantes** (os que mais contribuem para o número de blocos), sem criar submatriz de uma única coluna. Cortando entre eles, a matriz fica dividida em p+1 submatrizes.
3. Cada submatriz é mantida **intacta** (pode ser invertida). O que se otimiza é a **ordem** das submatrizes e a **orientação** (normal ou invertida) de cada uma.
4. Isso é um TSP: o depósito (coluna 0) mais **duas cidades por submatriz**, a coluna da ponta esquerda e a da ponta direita. As colunas internas são irrelevantes, porque seus vizinhos não mudam. As duas pontas de uma submatriz são forçadas a ficar adjacentes dando à aresta entre elas o peso −M (M grande).
5. Há 2ᵖ·p! rearranjos possíveis (menos o atual). O TSP de 2p+1 cidades encontra o melhor de todos de uma vez: uma **vizinhança de tamanho exponencial** explorada por um solver polinomial (aproximado).

Exemplo do artigo: uma matriz com 8 colunas e p = 3 gera um TSP de 7 cidades que escolhe a melhor de 2³·3! − 1 = 47 configurações. (Este número é o formal: p! × 2ᵖ − 1.)

> **Nota sobre a implementação:** o artigo diz resolver o TSP com Linkern (aproximado), não exatamente, porque p é grande.

### 4.4 Algoritmo completo (artigo)

```
1. Calcular W (O(m·n²))
2. π* ← tour de Lin–Kernighan (Linkern) sobre W, sem a coluna 0
3. repetir NBITER vezes:
     Best_Insertion(π)            # busca local até ótimo local
     Submatrices_Moving(π, p)     # vizinhança grande
     atualizar π* se melhorou
     π ← perturbação(π*  ou  π)   # metade das vezes parte do melhor, metade do atual
     recomputar nº de blocos
```

### 4.5 Perturbação

Em vez de trocar colunas aleatoriamente (como no ILS de Soares), Haddadi **perturba os custos** (técnica de Baxter 1981, citada por Lourenço et al. 2010):

1. Constrói-se W′: cada coeficiente w_ij é sorteado e, com probabilidade φ, **diminui V** (se w_ij ≥ V), ou com probabilidade φ **aumenta V**. Isso altera cerca de 200·φ % dos coeficientes.
2. Aplica-se **2-opt** sobre W′ à solução atual (ou à melhor).
3. A solução intermediária resultante é depois melhorada pela busca local com a W **original**.

**Por que 2-opt?** Um movimento de 2-opt entre as posições *k* e *j* inverte todo o trecho e provoca uma mudança de "distância" j−k+1 entre permutações. Se as colunas estão longe, a perturbação é grande e a busca local dificilmente a desfaz, que é exatamente o equilíbrio desejado entre diversificação e intensificação.

Parâmetros do artigo (Tabela 3): matrizes de densidade 2% usam V=1, φ=0,2, e as de 5% usam V=2, φ=0,2.

### 4.6 Aceitação e parada

* **Aceitação:** a perturbação parte alternadamente da melhor solução e da solução atual (50/50). Isso balanceia intensificação e diversificação.
* **Parada:** número fixo de iterações NBITER.

### 4.7 Complexidade

Construir W custa O(m·n²). Uma iteração custa O(n²) em `Best_Insertion` e na perturbação, O(m·n) para recontar blocos e, sobretudo, a resolução do TSP de 2p+1 cidades por Linkern.

### 4.8 A implementação deste repositório (`src/ils/ils.cpp`)

O artigo diz que o código original foi escrito em C. O arquivo do repositório é C++, uma implementação própria do algoritmo do artigo (não consegui determinar autoria pelo repositório). Ela é fiel à estrutura do artigo, com estes pontos a conhecer:

| Aspecto | Artigo | Código |
|---|---|---|
| Valor de *p* | parâmetro | **depende da iteração**: n/5 nas iterações 0–5, n/10 nas 6–11, n/20 depois (`getP`) |
| Iterações | NBITER | `--iterations`, padrão 24 |
| Aresta forçada | peso −M | peso 0 na aresta forçada e `BIGM + w` nas demais, com `BIGM = maxW·(2·nsubs+2)+1`. É equivalente, e evita pesos negativos |
| Cortes de `Submatrices_Moving` | p submatrizes = **p−1** maiores distâncias, sem submatriz unitária (TSP de 2p+1 cidades) | igual (p−1 cortes): percorre as distâncias em ordem decrescente e pula as posições 0, n−2 e as adjacentes a um corte já feito |
| Aceitação do TSP | melhor que o atual | só aceita se `contaBlocos(novo) < nb1` (estrito); tours que quebram uma aresta forçada são rejeitados e contados em `invalid_tours` |
| Perturbação | metade do melhor, metade do atual | iteração par parte do melhor (`π = π*`), ímpar parte do atual |
| Solver | Linkern | Linkern **ou** LKH (`--algorithm`) |

Detalhes do código:

* `buildW()` calcula W de tamanho (n+2)×(n+2) em O(m·n²) e guarda em `vector<vector<int>>`. A perturbação **copia** W (`Wp = W`) a cada iteração. A memória é O(n²) e, para instâncias com dezenas de milhares de colunas, isso é proibitivo.
* `bestInsertion` implementa o Algoritmo 2 do artigo com as duas passagens (k<j e k>j), usando `d = W[a][b]+W[b][c]−W[a][c]−W[d][b]−W[b][e]+W[d][e]` e `nb1 -= d/2`.
* `submatricesMoving` monta o TSP, chama o solver, decodifica o tour (invertendo as submatrizes em posição par), valida se é permutação e recontagem completa de blocos antes de aceitar.
* `twoOpt` é de primeira melhoria sobre W′, com complexidade O(n²) por passada.
* A solução inicial é um tour do solver sobre a matriz W completa (chamada 0), com as colunas fictícias removidas.

---

## 5. ENS: Exponential Neighborhood Search

### 5.1 Motivação

O ILS mistura várias peças (inserções, perturbação por custos, 2-opt). Haddadi observa que a vizinhança `Submatrices_Moving` é, sozinha, poderosa, e propõe um método **só com ela**: em cada iteração, parte-se da melhor solução, divide-se a matriz em submatrizes e resolve-se um TSP pequeno. Daí o nome *Exponential Neighborhood Search* (a vizinhança tem p!·2ᵖ elementos).

### 5.2 Passo a passo conceitual (artigo)

**Vizinhança pequena (Soares et al.).** Tome duas colunas j < k e inverta o trecho entre elas. O ganho é σ = w_{j−1,j} + w_{k,k+1} − w_{j−1,k} − w_{j,k+1}, e o número de blocos cai σ/2. Há O(n²) pares e cada um é avaliado em O(1).

**Generalização exponencial.** Partindo a matriz em p submatrizes consecutivas, cada uma pode (i) ficar como está ou ser invertida e (ii) ser colocada em qualquer posição. Isso dá p!·2ᵖ configurações. A resposta ótima da vizinhança sai de um TSP com 2p+1 cidades:

* cidade 0: coluna de zeros;
* cidades lᵢ e rᵢ: coluna da ponta esquerda e da ponta direita da submatriz *i*;
* matriz de distâncias Λ = Dᵀ(U−D) + (U−D)ᵀD, onde D contém só essas 2p+1 colunas;
* Λ(lᵢ, rᵢ) = −M para forçar lᵢ e rᵢ a ficarem adjacentes em qualquer tour ótimo.

O tour resultante, sem o nó 0, diz a ordem e a orientação das submatrizes.

**Como escolher os cortes (regra determinística, §2.4 do artigo).** Escolhem-se os p−1 pares de colunas adjacentes com maior distância (sem submatriz unitária). Os pares distantes são os que mais "custam", logo é onde vale cortar.

**Aleatoriedade (§2.6 do artigo).** Se a regra fosse sempre a mesma, o algoritmo ficaria preso num ótimo local e repetiria a mesma vizinhança infinitamente. Por isso o artigo alterna: nas iterações **pares**, a regra determinística; nas **ímpares**, cortes aleatórios (sempre sem submatriz de uma só coluna).

**Solução inicial (§2.7).** Em vez da matriz como veio, parte-se de um bom tour do solver sobre a W completa.

**Escolha de p (§3.3 do artigo).** O artigo conclui que p = n/10 é um bom compromisso entre qualidade e tempo.

**Algoritmo (artigo).**

```
entrada: A, p, NBITER
π*, b* ← solução inicial (tour do solver sobre W)
para it = 1..NBITER:
    particionar A(π*) em p submatrizes          (regra par/ímpar)
    montar Λ e resolver o TSP (Lin–Kernighan)
    remover o nó 0 do tour → nova permutação π
    se blocos(π) < b*: π*, b* ← π, blocos(π)
```

Como o TSP é resolvido de forma aproximada, a vizinhança não é explorada exaustivamente. O Lin–Kernighan é só um otimizador heurístico específico do problema, e qualquer outro serviria.

### 5.3 O código `src/ens/ens.c`

Conforme a nota no cabeçalho do arquivo e nossa memória do projeto, este é o **código original de Haddadi**, só adaptado para (i) aceitar o LKH além do Linkern, (ii) sementes determinísticas, diretório de trabalho privado, saída JSON e limite de tempo. **A lógica de busca é a do autor** e não deve ser "corrigida". Fluxo:

1. `read_data()` lê a instância e monta `a` (matriz), `orig` (cópia para validação).
2. `fill_file_in_TSPLIB_format()` calcula a matriz de Hamming completa (n+1)×(n+1) (com a coluna 0) e a escreve em TSPLIB `FULL_MATRIX`.
3. `Compute_numbcos_best()` resolve esse TSP (chamada 0), fixa `pi_best` e conta os blocos iniciais.
4. Laço principal, de 1 até `nb_iter` (padrão 500), com limite de tempo verificado entre iterações. Cada iteração chama `ens()`.
5. Validação final do melhor resultado (é permutação? a contagem de blocos bate com a recontagem sobre a matriz original?) e escrita atômica do JSON.

**Dentro de `ens()`:**

* `nbcol = n / RATIO`, com `RATIO = 10`, ou seja, **p = n/10 submatrizes** (o código publicado por Haddadi usava `RATIO = 5`).
* **Sorteio dos cortes.** Atribui-se a cada posição um número aleatório. Seleciona-se os `2·nbcol+1` maiores (retirando o máximo repetidamente), ordena-se por posição e força-se `col[1]=1` e `col[último]=n`. Mantêm-se só os elementos de índice **ímpar** da lista ordenada, de modo que os pontos de corte são estatísticas de ordem alternadas de uma amostra aleatória. O resultado é `nbsub = n/5` submatrizes de tamanho aleatório (média ≈ 5).
* **Cidades.** `limits[2j−1]` e `limits[2j]` são as colunas de ponta (esquerda e direita) da submatriz *j*. A matriz `small` guarda só essas colunas, mais a coluna 0 (zeros).
* **Distâncias.** `lenght[i][j]` é a distância de Hamming entre as colunas das cidades. As arestas entre as duas pontas de uma submatriz recebem `M = −1000` (**constante fixa**, o artigo usa M=200 apenas no exemplo).
* O TSP de `p+1 = 2·nbsub+1` nós vai ao solver pela chamada `solve_tsp(iter, …)`. **O código não passa tour inicial**: o solver começa do zero.
* **Validação do tour.** Depois de girar o tour para começar no nó 0, as posições (2j−1, 2j) devem conter as duas pontas de uma mesma submatriz. Se alguma aresta forçada foi quebrada, o tour é rejeitado e conta em `invalid_tours`.
* **Decodificação.** Para cada par, se `k<kk` copiam-se as colunas de `limits[k]` até `limits[kk]` em ordem direta, senão em ordem inversa. Isso constrói a nova matriz `b` e a nova permutação `src`.
* **Aceitação.** Recontam-se os blocos (1→0 mais um se a última coluna tem 1). O melhor só é substituído se **estritamente menor**. Cada iteração recomeça de `a_best`.

**Divergências entre o código e o artigo** (relevantes para a tese, porque os experimentos refletem o código):

| Aspecto | Artigo | Código |
|---|---|---|
| Regra de corte | pares: p−1 maiores distâncias; ímpares: aleatório | **sempre aleatório** |
| p | n/10 recomendado | `RATIO = 10` → p = n/10 (igual) |
| Penalidade M | exemplo com M=200 | `M = −1000` fixo |
| Tour inicial do solver | (não detalhado) | **nenhum**: o solver recomeça a cada iteração, então o resultado pode ser pior que a solução atual, e nesse caso é descartado |

**Complexidade por iteração:** amostragem dos cortes em O(n·p) (varredura repetida de máximos) mais uma ordenação por bolha em O(p²), distâncias em O(p²·m), e o TSP de 2p+1 cidades no solver. Para o setup inicial, o TSP completo e a matriz de Hamming completa custam O(n²·m) de tempo e O(n²) de memória.

---

## 6. MRNS: Mixed-Resolution Neighborhood Search

### 6.1 A motivação: duas resoluções

Os métodos anteriores têm resoluções opostas:

* **ENS / ILS** cortam a ordem inteira em blocos e resolvem o TSP só sobre as pontas. Têm **alcance global** (reordenam a matriz inteira), mas o **interior de cada bloco fica congelado**.
* Um **método de janela** (não incluído neste repositório) reotimiza uma **janela** de colunas uma a uma. Tem **resolução fina**, mas só enxerga a janela.

O MRNS combina as duas resoluções numa só vizinhança.

### 6.2 A ideia

Uma iteração do MRNS corta a ordem atual em **unidades**:

* uma **janela** de colunas consecutivas, em que **cada coluna é uma unidade** (resolução fina);
* **blocos** à esquerda e à direita da janela, que ficam intactos (resolução grossa).

Monta-se **um único TSP** com:

* **uma cidade** por coluna da janela;
* **duas cidades** por bloco (primeira e última coluna);
* **um depósito** (coluna de zeros).

As distâncias são de Hamming; as duas pontas de um bloco são ligadas por uma **aresta fixa**. O LKH parte do **arranjo atual** como tour inicial, e o tour devolvido é lido de volta como nova ordem de colunas (blocos reordenados e possivelmente invertidos, colunas da janela reordenadas livremente).

Veja o desenho com n = 20 colunas e orçamento de `cities = 13`:

```
posições:  0 1 2 3 4 5 6 | 7 8 9 10 11 12 | 13 14 15 16 17 18 19
unidades:  [B1 ][ B2   ]   c  c c  c  c  c   [      B3         ]
                           └── janela (6) ─┘

cidades:   depósito (1) + B1 (2) + B2 (2) + janela (6) + B3 (2) = 13
```

### 6.3 Componentes, um a um

#### (a) `ColumnStore`: matriz em *bitsets*

Cada coluna é um vetor de bits de *m* posições (`ceil(m/64)` palavras de 64 bits), armazenado por coluna. Nada de matriz n×n. As quantidades pareadas são calculadas **sob demanda** com `popcount`:

| função | conta |
|---|---|
| `hamming(a,b)` | linhas em que a e b diferem |
| `zerosToOnes(a,b)` | linhas com a=0 e b=1 (blocos **novos** ao colocar b depois de a) |
| `onesToZeros(a,b)` | linhas com a=1 e b=0 |
| `onesCount(c)` | linhas com 1 na coluna c |

A memória é n·⌈m/64⌉·8 bytes. É isso que permite instâncias gigantes.

#### (b) Avaliação: `countBlocks`

```
blocos(perm) = onesCount(perm[0]) + Σₖ zerosToOnes(perm[k−1], perm[k])
```

O primeiro termo é a coluna de zeros do início (todos os 1s da primeira coluna abrem um bloco). Custo O(n·m/64).

#### (c) Plano de tamanhos: `planSizes(n, cities, windowShare)`

Divide o orçamento de cidades entre janela e blocos.

* Se **n+1 ≤ cities**, a janela cobre todas as colunas, sem blocos. O TSP é a instância inteira, ou seja, o MRNS vira "LKH puro".
* Senão: `janela = min(⌊windowShare·(cities−1)⌋, cities−5)` e `blocos = (cities−1−janela)/2`. O limite `cities−5` garante pelo menos **2 blocos** (um de cada lado da janela). Vale sempre `1 + janela + 2·blocos ≤ cities`.

No exemplo: `cities=13`, `windowShare=0,5` → janela = min(6, 8) = 6 e blocos = (12−6)/2 = 3.

**Efeito de escala:** o TSP tem no máximo `cities` nós **qualquer que seja o tamanho da instância**. Em instâncias maiores, os blocos apenas ficam mais longos.

#### (d) Escolha da janela

A posição inicial é sorteada uniformemente em [0, n−janela]. Cada coluna da janela vira uma unidade unitária.

#### (e) Cortes dos blocos: `sampleCuts`, `makeUnits`, `addRegion`

Fora da janela, a ordem é cortada em blocos. Os blocos disponíveis são repartidos entre a região esquerda e a direita proporcionalmente ao comprimento (arredondando e garantindo pelo menos 1 de cada lado quando ambas existem). Em cada região escolhem-se `numBlocos−1` pontos de corte distintos.

A regra `--cutRule` decide como:

* **`weighted` (padrão):** cada junção entre duas colunas adjacentes recebe peso igual à distância de Hamming entre elas, e as junções são sorteadas **sem reposição, com probabilidade proporcional ao peso**. Isto usa a amostragem de Efraimidis–Spirakis: chave `log(u)/w`, com u uniforme em (0,1), mantendo as maiores chaves. Quanto maior o peso, mais perto de zero fica a chave (logo, maior). Junção com Hamming 0 (colunas idênticas) recebe peso 0,5, para manter uma chance pequena. **Consequência:** as junções **fracas** (colunas dissimilares, que geram muitos blocos) são cortadas primeiro. É a versão aleatorizada da regra determinística do ENS (p maiores distâncias).
* **`uniform`:** todas as junções são equiprováveis. Isto é parecido com o ENS do código.

Cortar numa junção ruim a transforma numa aresta **livre** do TSP, que o LKH pode corrigir. As junções boas ficam dentro dos blocos e são preservadas.

#### (f) TSP reduzido: `buildReducedTsp`, `distance`, `writeProblem`

* A cidade 0 é o depósito. As unidades vêm na ordem das posições: uma coluna unitária vira uma cidade, e um bloco vira duas cidades consecutivas (`firstNode`, `lastNode`).
* `distance(a,b)`: distância de Hamming entre as colunas das cidades; o depósito é a coluna de zeros (distância = `onesCount`).
* O arquivo TSPLIB usa pesos explícitos (`UPPER_ROW`) e a seção **`FIXED_EDGES_SECTION`**, com uma aresta (primeira, última) por bloco. **Diferença para o ENS e o ILS:** não há peso −M nem BIGM, porque a aresta fixa mantém o **peso real**. Quem garante a adjacência das pontas é o LKH, e o peso real é o que permite a conta exata da seção 6.4.
* `writeInitialTour`: o arranjo atual como tour (cidades 1..N na ordem). Assim o LKH **começa da solução atual**.

#### (g) Decodificação: `decodeTour`

Recebe o tour do LKH (um ciclo, começando em qualquer ponto):

1. Verifica que é permutação das cidades.
2. Gira o ciclo para começar no depósito e lê as cidades seguintes.
3. Coluna unitária: emite a coluna. Bloco: se aparece (primeira, última), emite as colunas em ordem direta; se (última, primeira), em ordem **inversa**; qualquer outra combinação (par quebrado) devolve `false`.
4. Confere se o resultado é permutação das n colunas.

Aceita os dois sentidos do ciclo: o resultado é a mesma ordem ou a sua inversa, ambas com o mesmo custo.

### 6.4 Por que o método é exato (a identidade do custo)

Seja uma ordem qualquer. Com o depósito nas duas pontas, a seção 2.1 mostra que

```
2 × blocos = Σ (Hamming entre adjacentes, incluindo as ligações com o depósito)
```

No TSP reduzido, o ciclo é depósito → unidades → depósito. Quando um bloco entra no tour, o ciclo contém a **aresta fixa** (primeira, última), de peso H(primeira, última). Na ordem real, essa aresta é substituída pelo **caminho interno** do bloco, cuja soma de distâncias adjacentes é I_u e **não muda** (qualquer que seja a orientação, porque Hamming é simétrica). Logo:

```
2 × blocos(nova ordem)  =  comprimento_do_ciclo  −  Σ_blocos H(primeira,última)  +  Σ_blocos I_u
```

É o que `predictedBlocks` calcula. O laço principal calcula o custo **duas vezes** (pela fórmula do TSP e recontando a ordem decodificada) e lança `std::logic_error` se divergirem. Isso transforma um erro silencioso de modelagem em falha imediata. Os testes verificam a identidade em matrizes e arranjos aleatórios.

Consequência: **minimizar o TSP é o mesmo que minimizar blocos**, dentro da vizinhança definida pelas unidades. A vizinhança contém todos os rearranjos de unidades com inversão de blocos, de tamanho p!·2ᵖ para p blocos (as colunas da janela só podem ser reordenadas, sem inversão própria).

### 6.5 O laço de busca: `solve`

```
perm ← solução inicial            (greedy ou identity)
custo ← countBlocks(perm)
plano ← planSizes(n, cities, windowShare)
para iter = 1, 2, …:
    parar se: tempo esgotado / iterations / noImprovement
    janela ← posição aleatória
    unidades ← makeUnits(perm, janela, plano, cutRule)
    tsp ← buildReducedTsp; escrever problem.tsp e initial.tour
    tour ← LKH (semente derivada de seed e iter; TIME_LIMIT = tempo restante)
    candidato ← decodeTour(...)        # se inválido: contar e seguir
    custoNovo ← countBlocks(candidato)
    verificar custoNovo == predictedBlocks     # senão logic_error
    se custoNovo < custo:  aceitar
    senão, se igual e --acceptEqual:  trocar de arranjo mesmo sem melhorar
```

**Solução inicial (`initialSolution`).**
* `greedy` (padrão): vizinho mais próximo. Começa numa coluna aleatória e, a cada passo, anexa a coluna não visitada com menor `zerosToOnes(atual, c)`, isto é, a que abre menos blocos novos. Custo O(n²·m/64).
* `identity`: a ordem do arquivo. Use em instâncias enormes, onde o O(n²) do greedy é caro.

**Parada:** `time_limit` (checado entre iterações e repassado ao LKH como o tempo restante), `iterations`, `no_improvement` (iterações seguidas sem melhora; 0 desliga) ou `trivial` (n < 3).

**Resultado de cada iteração** (mutuamente exclusivos): `improved`, `equal`, `worse` (nunca esperado, já que o LKH parte do arranjo atual) ou `invalid` (tour não decodificável).

### 6.6 Parâmetros

| opção | padrão | efeito |
|---|---|---|
| `--cities` | 1000 | máximo de nós do TSP por iteração (≥ 5). É o **dial de escala**: mais cidades dão vizinhança maior e LKH mais lento |
| `--windowShare` | 0,5 | fração das cidades dada à janela fina, em [0,1). 0 = só blocos (estilo ENS); perto de 1 = quase só janela (estilo método de janela) |
| `--cutRule` | weighted | `weighted` ou `uniform` |
| `--init` | greedy | `greedy` ou `identity` |
| `--acceptEqual` | 0 | aceita arranjo diferente de custo igual (movimento em platô) |
| `--maxTrials` | 0 | `MAX_TRIALS` do LKH (0 = padrão do LKH) |
| `--iterations`, `--timeLimit`, `--noImprovement` | 1000, 3600, 0 | critérios de parada |
| `--seed` | 1 | fixa toda a execução |

### 6.7 Saída e instrumentação

O JSON usa os nomes dos outros métodos (`best_blocks`, `permutation` em base 1, `history`) e acrescenta `time_to_best_s`, `iteration_to_best`, `timing_s` (onde o tempo vai: `init`, `units`, `write`, `lkh`, `decode`), `outcomes`, `lkh` (chamadas, tempo, estouros de limite, `max_cities_used`, `mean_cities`), `memory_kb` e `plan`. O `main.cpp` valida a solução final (é permutação e a contagem confere) antes de escrever, e a escrita é atômica (arquivo temporário e `rename`).

### 6.8 Testes

`tests/test_mrns.cpp` compara com oráculos independentes (avaliador denso, força bruta sobre todos os arranjos das unidades). Verifica a identidade do custo, o orçamento de cidades, a amostragem dos cortes, a decodificação, que o LKH no TSP reduzido encontra o melhor dos p!·2ᵖ rearranjos, que uma janela sobre todas as colunas resolve instâncias minúsculas ao ótimo, e as regras de parada. `tests/test_cli.py` roda o binário e recalcula cada custo reportado em Python. **Executei ambos nesta revisão: 23 e 12 testes, todos passaram.**

---

## 7. Revisão crítica do código do MRNS

### 7.1 O que está correto (verificado por leitura e por teste)

1. **Identidade de custo.** A soma dos Hamming com o depósito dá 2×blocos, e a correção por aresta fixa e caminho interno em `predictedBlocks` está certa para blocos de qualquer tamanho (inclusive 2, onde a aresta fixa coincide com o caminho interno) e nas duas orientações.
2. **Monotonicidade.** Como o `initial.tour` é a ordem atual e o LKH só devolve um tour de custo menor ou igual ao de partida, o resultado "pior" não ocorre. O código ainda contabiliza `worseResults`.
3. **Amostragem ponderada.** A chave `log(u)/w` com as maiores chaves é a forma correta do esquema de Efraimidis–Spirakis, e `uniform01` nunca devolve 0 nem 1 (o log é seguro).
4. **Orçamento de cidades.** `1 + janela + 2·blocos ≤ cities` vale por construção. Blocos de uma coluna viram uma única cidade, o que só reduz o total.
5. **Decodificação robusta.** Rejeita tours que não são permutação ou que quebram um par de pontas, e aceita os dois sentidos do ciclo.
6. **Reprodutibilidade.** Toda aleatoriedade deriva de `seed` (PRNG portátil e semente do LKH por iteração).
7. **Escalabilidade de memória.** Não há nada O(n²) além do `greedy` opcional. Cada iteração custa O(n·m/64) para ponderar junções, mais O(N²·m/64) para escrever o TSP de N ≤ cities nós.

### 7.2 Observações e riscos (nenhum é erro de correção)

1. **`TIME_LIMIT` do LKH é um limite brando.** No fonte do LKH-3 (`FindTour.c`), o tempo é verificado **apenas entre tentativas** (*trials*), e o relógio começa depois do pré-processamento (ascensão do subgradiente, que é O(N²) por iteração). O MRNS passa ao LKH "o tempo restante", então a última chamada pode ultrapassar o `timeLimit` global, e o excesso cresce com `cities`. O campo `lkh.time_limit_hits` só conta quando o LKH imprime "Time limit exceeded". Convém tratar `elapsed_s` como podendo exceder o limite.
2. **A janela cobre as pontas da ordem com menos frequência.** Sorteando o início uniformemente em [0, n−janela], a primeira coluna só entra na janela se o início for 0 (probabilidade 1/(n−janela+1)), enquanto uma coluna central entra com probabilidade ≈ janela/(n−janela+1). As pontas continuam sendo reotimizadas como pontas de bloco, mas com resolução fina bem mais rara. Se for relevante, pode-se sortear o início de forma que as pontas sejam sobreamostradas.
3. **É uma descida pura.** Só aceita estritamente melhor (`--acceptEqual` é opcional e vem desligado). A diversificação vem exclusivamente dos cortes e janelas aleatórios e da semente do LKH. Não há perturbação como no ILS. Quando `n+1 ≤ cities`, os cortes nem existem, e cada iteração é só uma nova execução do LKH a partir da melhor solução.
4. **O custo de cada iteração cresce com `cities`.** O LKH usa `MAX_TRIALS` igual à dimensão por padrão. Com `--cities=1000`, uma iteração roda até ~1000 tentativas e leva muito mais tempo que uma de `--cities=60`. `--maxTrials` existe para controlar isso, e `windowShare` e `cities` interagem com ele.
5. **O `greedy` usa o custo direcionado** (`zerosToOnes`), e não Hamming, e começa numa coluna aleatória. Isso é coerente com o problema (o custo exato de anexar a coluna), mas é uma heurística de construção O(n²), por isso a recomendação de `identity` para instâncias enormes.
6. **Formatação numérica do `TIME_LIMIT`.** O arquivo `.par` escreve `timeLimit` com a precisão padrão de `ostream` (6 dígitos significativos). Para limites ≥ 10⁶ s sairia em notação científica (o LKH lê via `%lf`, então não é problema na prática).

### 7.3 Sugestões

* Registrar no JSON o tempo de pré-processamento do LKH, se o limite brando for relevante para a comparação com os outros métodos (ENS e ILS têm a mesma limitação de granularidade, pois o limite só é checado entre iterações).
* Documentar nos experimentos que MRNS e ENS/ILS não são comparáveis em memória: ENS e ILS exigem O(n²) para W.
* Se a cobertura das pontas importar, avaliar o sorteio da janela com *clamp* ou janela circular (a ordem é um caminho, então o ciclo só vale como estratégia de amostragem).

---

## 8. Comparação entre os métodos

| | **ILS (Haddadi)** | **ENS (Haddadi)** | **MRNS** |
|---|---|---|---|
| Ideia | busca local + perturbação | só a vizinhança exponencial | vizinhança exponencial **mais** janela fina |
| Redução ao TSP | W completa (n+2)² | W completa na partida; depois TSP de 2p+1 cidades | **nunca** monta W completa; TSP de ≤ `cities` nós |
| Unidade de reordenação | colunas (inserção) e submatrizes | submatrizes | colunas da janela **e** blocos |
| Interior dos blocos | congelado na vizinhança grande | congelado | congelado fora da janela; livre dentro dela |
| Escolha dos cortes | p maiores distâncias, determinístico | no código, **aleatório**; no artigo, par/ímpar | amostragem ponderada por Hamming (ou uniforme) |
| Aresta das pontas do bloco | −M / BIGM | −M (= −1000 no código) | **aresta fixa** com peso real |
| Tour inicial do solver | não | não | **sim** (arranjo atual) |
| Diversificação | perturbação de custos + 2-opt | cortes aleatórios | cortes e janelas aleatórios |
| Aceitação | melhor, alternando melhor/atual | só melhor | só melhor (igual opcional) |
| Memória | O(n²) | O(n²) | O(n·m/64) |
| Solver | Linkern ou LKH | Linkern ou LKH | LKH |

---

## 9. Glossário

* **1-bloco:** sequência máxima de 1s consecutivos em uma linha.
* **C1P:** propriedade dos 1s consecutivos; existe permutação com um bloco por linha.
* **Distância de Hamming (w_ij):** número de linhas em que as colunas i e j diferem.
* **Depósito / coluna fictícia:** coluna de zeros que fecha o caminho em um ciclo e conta os blocos das pontas.
* **δ-avaliação:** cálculo O(1) do ganho de mover uma coluna, a partir de W.
* **Submatriz / bloco:** trecho contíguo de colunas tratado como unidade indivisível.
* **Vizinhança exponencial:** conjunto de p!·2ᵖ rearranjos de p submatrizes, explorado por um TSP de 2p+1 cidades.
* **Aresta fixa / forçada:** aresta que o tour é obrigado a usar; liga as duas pontas de um bloco.
* **Janela:** trecho de colunas, cada uma como cidade própria, no MRNS.
* **LKH / Linkern:** solvers heurísticos de TSP baseados em Lin–Kernighan.
* **ILS:** *Iterated Local Search*, ciclo de busca local, perturbação e aceitação.

## Referências (em `thesis/review/`)

* Haddadi, S. (2021). *Iterated local search for consecutive block minimization.* Computers & Operations Research 131, 105273.
* Haddadi, S. (2021). *Exponential neighborhood search for consecutive block minimization.* International Transactions in Operational Research.
* Soares, L. C. R.; Reinsma, J. A.; Nascimento, L. H. L.; Carvalho, M. A. M. (2020). *Heuristic methods to consecutive block minimization.* Computers & Operations Research 120, 104948.
* Haddadi, S.; Layouni, Z. (2008). (heurística com garantia de 50% e redução do CBM ao TSP; ver bibliografia dos artigos em `thesis/review/`.)
