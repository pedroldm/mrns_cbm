# Base: o que você precisa saber antes dos métodos

Este arquivo explica as três ideias que ILS, ENS e MRNS usam. Leia ele primeiro. Depois, cada método tem seu próprio arquivo:

* [01-ils.md](01-ils.md)
* [02-ens.md](02-ens.md)
* [03-mrns.md](03-mrns.md)

---

## 1. O problema

Você tem uma tabela de 0s e 1s (a matriz **A**). Pode **trocar as colunas de lugar** como quiser, mas não pode mexer nas linhas nem nos valores.

O objetivo é deixar os 1s de cada linha o mais "juntinhos" possível. Chamamos cada sequência de 1s seguidos de **bloco**. Queremos **o menor número total de blocos** somando todas as linhas.

Exemplo, 3 linhas e 4 colunas, na ordem 1 2 3 4:

```
         col: 1 2 3 4
linha 1:      1 1 0 1     blocos: [1 1] e [1]    -> 2
linha 2:      1 0 1 1     blocos: [1] e [1 1]    -> 2
linha 3:      0 1 1 1     blocos: [1 1 1]        -> 1
                                        total  =  5
```

Se trocarmos para a ordem 1 2 4 3:

```
         col: 1 2 4 3
linha 1:      1 1 1 0     -> 1 bloco
linha 2:      1 0 1 1     -> 2 blocos
linha 3:      0 1 1 1     -> 1 bloco
                     total = 4
```

Melhorou de 5 para 4. Por busca exaustiva, 4 é o melhor possível aqui.

O problema se chama **CBM** (*Consecutive Block Minimization*). Com poucas colunas dá para testar todas as ordens. Com centenas ou milhares, não dá (são n! ordens), então usamos **heurísticas**: métodos que acham soluções boas sem garantia de achar a melhor.

---

## 2. Ideia 1: o CBM vira um problema de caixeiro-viajante (TSP)

### Distância entre duas colunas

A **distância de Hamming** entre duas colunas é o número de linhas em que elas têm valores diferentes.

Na matriz acima, as colunas 1 e 2 são `(1,1,0)` e `(1,0,1)`. Elas diferem na linha 2 e na linha 3, então a distância é 2.

### A coluna de zeros

Imagine uma coluna extra só de zeros, que chamamos de **depósito**. Ela fica antes da primeira coluna e depois da última (como se a ordem fosse um círculo).

### O truque

Em uma linha, cada bloco de 1s tem uma **entrada** (0 vira 1) e uma **saída** (1 vira 0). Quando percorremos as colunas em ordem, a distância de Hamming entre vizinhas conta justamente essas mudanças. Com zeros nas pontas, o resultado é:

```
soma das distâncias entre colunas vizinhas  =  2 × (número de blocos)
```

Conferindo no exemplo (ordem 1 2 3 4): as distâncias são depósito→1 = 2, 1→2 = 2, 2→3 = 2, 3→4 = 1, 4→depósito = 3. A soma é 10, que é 2 × 5 blocos. Bate.

### Consequência

Achar a ordem com menos blocos é o mesmo que achar o **menor caminho que passa por todas as colunas e volta ao depósito**, em que a "distância" é a de Hamming. Isso é exatamente o **problema do caixeiro-viajante (TSP)**.

Existem programas muito bons para TSP, chamados de **solvers**. Usamos dois:
* **Linkern**
* **LKH**

Ambos são heurísticas (baseadas em Lin–Kernighan). Não garantem o ótimo, mas costumam chegar muito perto.

### A matriz W

**W** é a tabela com todas as distâncias de Hamming entre pares de colunas (incluindo o depósito). No exemplo:

```
        0  1  2  3  4
   0 [  0  2  2  2  3 ]
   1 [  2  0  2  2  1 ]
   2 [  2  2  0  2  1 ]
   3 [  2  2  2  0  1 ]
   4 [  3  1  1  1  0 ]
```

(0 é o depósito; 1 a 4 são as colunas.)

**Problema:** W tem n×n entradas. Com n = 10.000 colunas, são 100 milhões de números. Com n = 100.000, 10 bilhões. Isso não cabe na memória.

Guarde isso: **ILS e ENS constroem W inteira. O MRNS não.**

---

## 3. Ideia 2: "blocos" de colunas (submatrizes)

Resolver o TSP com **todas** as colunas é pesado. Então os métodos usam um truque: **cortar** a ordem atual em pedaços consecutivos e tratar cada pedaço como uma peça indivisível.

```
ordem atual:   1 2 3 | 4 5 | 6 7 8 9 | 10 11
                 A      B       C         D
```

Cada peça pode ser:
1. **colocada em outra posição** (A depois de C, por exemplo);
2. **invertida** (3 2 1 em vez de 1 2 3).

O interior de uma peça não muda, então a contribuição interna dela ao número de blocos é a mesma de antes. **Só importa o que acontece nas emendas entre peças**, e nas emendas só aparecem as colunas das **pontas** de cada peça.

Por isso, cada peça vira só **2 cidades** no TSP (ponta esquerda e ponta direita), mais o depósito. Com p peças, o TSP tem **2p + 1 cidades**, bem menor que n.

### Como impedir que o TSP "abra" uma peça

As duas pontas de uma peça precisam ficar juntas no tour. O TSP recebe uma **aresta obrigatória** ligando as duas pontas de cada peça. Quando o tour passa pelas pontas, entrar pela esquerda significa "peça normal", entrar pela direita significa "peça invertida".

### Por que "exponencial"

Com p peças, o número de arranjos possíveis é:

* p! ordens possíveis das peças;
* 2 orientações (normal ou invertida) para cada uma, ou seja, 2ᵖ.

Total: **p! · 2ᵖ** arranjos. Com p = 20, são mais de 10²⁴. Impossível testar um por um, mas o solver de TSP varre esse espaço enorme de forma inteligente. É a **vizinhança exponencial**.

### Exemplo pequeno (conferido por script)

Matriz do começo, ordem 1 2 3 4 (5 blocos). Cortando em 2 peças, `[1 2]` e `[3 4]`, há 2!·2² = 8 arranjos:

| arranjo | blocos |
|---|---|
| 1 2 3 4 (atual) | 5 |
| 1 2 4 3 | 4 |
| 2 1 3 4 | 5 |
| 2 1 4 3 | 4 |
| 3 4 1 2 | 4 |
| 3 4 2 1 | 4 |
| 4 3 1 2 | 5 |
| 4 3 2 1 | 5 |

O melhor tem 4 blocos. O TSP de 2·2+1 = 5 cidades acha isso de uma vez.

---

## 4. Ideia 3: busca local e perturbação

Quase toda heurística deste projeto segue este ciclo:

1. Parte de uma solução.
2. **Tenta melhorar** com movimentos pequenos (busca local) até não achar mais melhoria. Isso é um **mínimo local**: o melhor da redondeza, mas talvez não o melhor de todos.
3. Se estiver preso, dá um **chacoalhão** (perturbação) para sair do buraco e tenta de novo.
4. Guarda a melhor solução vista.

---

## 5. Glossário rápido

| termo | significa |
|---|---|
| bloco / 1-bloco | sequência de 1s consecutivos em uma linha |
| distância de Hamming | número de linhas em que duas colunas diferem |
| depósito | coluna de zeros que fecha o ciclo |
| W | tabela de todas as distâncias de Hamming |
| TSP | problema do caixeiro-viajante: o menor ciclo passando por todas as cidades |
| solver (Linkern, LKH) | programa que resolve TSP de forma aproximada |
| peça / submatriz | trecho de colunas consecutivas tratado como unidade |
| aresta obrigatória | aresta que o tour é forçado a usar (liga as pontas de uma peça) |
| vizinhança | conjunto de soluções que se alcançam com um movimento |
| mínimo local | solução que nenhum movimento da vizinhança melhora |
