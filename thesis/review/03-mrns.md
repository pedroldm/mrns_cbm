# MRNS (Mixed-Resolution Neighborhood Search)

Pré-requisito: [00-base.md](00-base.md). Recomendado: [02-ens.md](02-ens.md). Código: `src/mrns/`.

O MRNS é o método proposto neste trabalho.

---

## Em uma frase

O MRNS faz como o ENS (peças + TSP), mas **uma região da ordem fica "aberta"**: lá, cada coluna é uma cidade própria e pode ser reorganizada livremente. Fora dessa região, a ordem é cortada em peças como no ENS. E, ao contrário do ENS e do ILS, **nunca monta a matriz W inteira**.

---

## Os dois problemas que ele resolve

### Problema 1: o ENS não mexe dentro das peças

No ENS, uma peça é indivisível. Se o defeito está no meio dela, aquela iteração não o corrige.

### Problema 2: memória

W tem n×n números. Com n grande, não cabe na memória.

---

## A ideia: duas resoluções na mesma iteração

Cada iteração escolhe uma **janela** de colunas consecutivas. A ordem fica dividida assim:

```
posição:   0 1 2 3 4 5 6 | 7  8  9 10 11 12 | 13 14 15 16 17 18 19
           [B1 ][  B2   ]   c  c  c  c  c  c   [       B3        ]
                            └──── janela ────┘
```

* **Janela** (resolução fina): cada coluna é uma cidade do TSP. Pode ser reorganizada livremente.
* **Blocos** (resolução grossa), fora da janela: cada bloco é uma peça com 2 cidades (as pontas), como no ENS. Pode ser movida e invertida, mas não aberta.

Tudo isso vira **um único TSP**. Com n = 20 colunas e orçamento de 13 cidades:

```
depósito (1) + B1 (2) + B2 (2) + janela (6) + B3 (2) = 13 cidades
```

### O orçamento `cities`

O TSP nunca passa de `cities` nós (padrão 1000), **qualquer que seja n**. Em instâncias maiores, os blocos simplesmente ficam mais compridos. É por isso que o método escala: o solver sempre vê um problema de tamanho limitado.

---

## O algoritmo

```
1. Solução inicial (greedy ou a ordem do arquivo).
2. Calcule o plano: quantas cidades para a janela, quantas para blocos.
3. Repita:
     a) Pare se: tempo esgotado, iterações esgotadas ou sem melhora por muito tempo.
     b) Sorteie a posição da janela.
     c) Corte o resto em blocos.
     d) Monte o TSP e escreva também o tour inicial = ordem ATUAL.
     e) Rode o LKH.
     f) Decodifique o tour em uma nova ordem.
     g) Se tem menos blocos: aceite.
```

---

## Peça por peça

### 1. Plano de tamanhos (`planSizes`)

Divide as `cities` entre janela e blocos:

* Se n+1 ≤ cities, a janela cobre **todas** as colunas, sem blocos. É "LKH puro" na instância inteira.
* Senão:
  ```
  janela = min( ⌊windowShare × (cities−1)⌋ , cities−5 )
  blocos = (cities − 1 − janela) / 2
  ```
  O `cities−5` garante pelo menos 2 blocos (um de cada lado da janela).

Exemplo: cities = 13, windowShare = 0,5: janela = min(6, 8) = 6; blocos = (12−6)/2 = 3. Confere com o desenho acima.

`windowShare` é o botão principal:
* 0 → só blocos, parecido com o ENS;
* perto de 1 → quase só janela, parecido com um método de janela.

### 2. Posição da janela

Sorteada uniformemente entre 0 e n − janela, a cada iteração. Então a janela varre a ordem inteira ao longo do tempo.

### 3. Cortes dos blocos (`--cutRule`)

Fora da janela, escolhem-se pontos de corte:

* **`weighted` (padrão):** a chance de cortar numa emenda é **proporcional à distância de Hamming** entre as duas colunas vizinhas. Emendas ruins (colunas diferentes) são cortadas com mais frequência. É a versão aleatorizada da regra "cortar nas piores emendas" do ILS e do artigo do ENS.
* **`uniform`:** todas as emendas têm a mesma chance.

**Por que cortar nas emendas ruins?** Uma emenda que fica **dentro** de um bloco fica congelada. Uma emenda **cortada** vira aresta livre do TSP, que o LKH pode consertar. Então cortamos onde há mais a consertar e protegemos o que já está bom.

### 4. TSP reduzido e aresta fixa

* Cidade 0 = depósito.
* Coluna da janela = 1 cidade.
* Bloco = 2 cidades (primeira e última coluna), ligadas por uma **aresta fixa**.

**Diferença para ILS e ENS:** lá, a aresta obrigatória tem peso artificial (−M ou BIGM). Aqui o LKH recebe uma lista de arestas fixas (`FIXED_EDGES_SECTION`), e a aresta mantém o **peso real**. Isso é o que permite a conta exata abaixo.

### 5. O LKH parte da solução atual

O MRNS escreve a **ordem atual como tour inicial** do LKH. Assim o LKH só pode devolver algo de custo **igual ou menor**. O ENS recomeça do zero a cada iteração.

### 6. Decodificação

O LKH devolve um ciclo de cidades. O MRNS:

1. Confere que é uma permutação das cidades.
2. Gira o ciclo para começar no depósito.
3. Lê as cidades: coluna da janela, emite a coluna; bloco (primeira, última), emite normal; bloco (última, primeira), emite **invertido**; qualquer outra combinação é par quebrado e invalida.
4. Confere que o resultado é permutação das n colunas.

---

## Por que o custo bate exatamente

O custo do ciclo do TSP **não é** o número de blocos da ordem real, porque no TSP a aresta fixa de um bloco vale H(primeira, última), enquanto na ordem real há o caminho interno do bloco. A correção é:

```
2 × blocos(nova ordem) = comprimento do ciclo − Σ H(pontas de cada bloco) + Σ (caminho interno de cada bloco)
```

O caminho interno de um bloco **não muda** (nem ao inverter), então é uma constante. Logo **minimizar o TSP é o mesmo que minimizar os blocos**, dentro da vizinhança.

O código calcula o custo duas vezes (pela fórmula e recontando a ordem decodificada) e dá erro se divergirem. Se houver bug de modelagem, aparece na hora.

---

## Solução inicial (`--init`)

* **`greedy` (padrão):** começa numa coluna aleatória e, a cada passo, anexa a coluna ainda não usada que **abre menos blocos novos**. Custo O(n²·m/64).
* **`identity`:** usa a ordem do arquivo. Recomendado em instâncias enormes, onde o greedy é caro.

---

## Memória: por que não precisa de W

Cada coluna é guardada como uma sequência de bits (*bitset*). A distância de Hamming entre duas colunas é calculada **na hora**, com instruções de contagem de bits (`popcount`), em m/64 operações.

Memória total: n × ⌈m/64⌉ × 8 bytes. Nada de n². Só a solução inicial `greedy` é O(n²) em **tempo**.

---

## Parâmetros principais

| opção | padrão | efeito |
|---|---|---|
| `--cities` | 1000 | tamanho máximo do TSP. Mais cidades = vizinhança maior e LKH mais lento |
| `--windowShare` | 0,5 | fração das cidades na janela. 0 = estilo ENS; perto de 1 = estilo método de janela |
| `--cutRule` | weighted | `weighted` ou `uniform` |
| `--init` | greedy | `greedy` ou `identity` |
| `--acceptEqual` | 0 | aceita arranjo diferente de custo igual (para andar em platôs) |
| `--maxTrials` | 0 | tentativas do LKH (0 = padrão dele) |
| `--iterations`, `--timeLimit`, `--noImprovement` | 1000, 3600, 0 | critérios de parada |
| `--seed` | 1 | torna a execução reproduzível |

---

## Adaptação? Não

`cities` e `windowShare` são fixos durante a execução. O que muda a cada iteração é **a posição da janela** e **os cortes dos blocos**. O único comportamento adaptativo é a parada por `--noImprovement` (N iterações seguidas sem melhora).

---

## Pontos de atenção

1. **O limite de tempo do LKH é "brando".** Ele só verifica o tempo entre tentativas e depois do pré-processamento. A última chamada pode ultrapassar o limite global, e o excesso cresce com `cities`.
2. **As pontas da ordem entram menos na janela.** A primeira coluna só entra se a janela começar em 0. Elas ainda são otimizadas como pontas de bloco, mas com resolução fina mais rara.
3. **É uma descida pura.** Só aceita melhora estrita. A diversificação vem dos cortes e janelas aleatórios e da semente do LKH. Não há perturbação como no ILS.
4. **Custo por iteração cresce com `cities`.** O LKH usa por padrão tantas tentativas quanto nós. Use `--maxTrials` para controlar.

---

## Comparação com ENS

| | ENS | MRNS |
|---|---|---|
| peças | todas indivisíveis | só fora da janela |
| janela fina | não | sim |
| tamanho do TSP | 2p+1 (p = n/5) | até `cities`, fixo |
| memória | O(n²) | O(n·m/64) |
| tour inicial no solver | nenhum | solução atual |
| aresta das pontas | peso −M | aresta fixa com peso real |
| cortes | aleatórios uniformes | ponderados por Hamming (padrão) |
| solver | Linkern ou LKH | LKH |
