# ENS e ILS: conformidade com os artigos e com o código original

Este documento registra, com justificativa, tudo que o ENS e o ILS deste repositório fazem de diferente do que é descrito nos artigos de Haddadi (2021), e do que o ENS faz de diferente do código original publicado.

**Fontes comparadas**

| item | fonte |
|---|---|
| Artigo ENS | S. Haddadi, *Exponential neighborhood search for consecutive block minimization*, ITOR (2021) (`Exponential neighborhood search…pdf`) |
| Artigo ILS | S. Haddadi, *Iterated local search for consecutive block minimization*, COR 131 (2021) 105273 (`Iterated local search…pdf`) |
| ENS original | <https://github.com/salimhaddadi/ENS-_for_CBM> (`ENS_for_CBM.c`, 385 linhas, commit `75b7862`) |
| ENS deste repositório | `src/ens/ens.c` |
| ILS deste repositório | `src/ils/ils.cpp` (não há código original de Haddadi para o ILS no repositório, então a referência é só o artigo) |

**Critério adotado** (pedido do usuário):

1. Parâmetro que o artigo relata de um jeito e o código usa de outro: o código passa a seguir o artigo **se a mudança não tem custo de implementação**.
2. Condição, função ou critério que o artigo define e o código não implementa: **não é implementado**, só relatado aqui.
3. Mudanças de instrumentação (semente, métricas, arquivos, suporte ao LKH) não alteram a busca e são justificadas em separado.

---

## Parte 1. ENS

### 1.1 Resumo

A lógica de busca de `ens()` é a do código original. Foi verificado por `diff` da função, depois de remover espaços e comentários. As diferenças estão em quatro grupos: instrumentação (§1.2), correções de fragilidades do original (§1.3), política de orçamento de tempo (§1.4) e divergências entre o artigo e o código (§1.5, §1.6).

### 1.2 Instrumentação, métricas e suporte ao LKH (a busca não muda)

| mudança | justificativa |
|---|---|
| Sementes: `rand()`/`srand(time(0))` viram splitmix64 derivado de `--seed`; cada chamada `k` do solver recebe `cbm_derive_seed(seed, k)` (`-s` no Linkern, `SEED` no LKH) | Reprodutibilidade. O original dependia do relógio. Os 31 bits altos do splitmix64 têm a mesma faixa que `rand()` (0 a 2³¹−1), então o sorteio das colunas é equivalente. |
| Diretório de trabalho privado (`--workDir`) em vez dos arquivos fixos `tsp`, `sol`, `tsp.sol`, `aux` | Execuções concorrentes se sobrescreviam. |
| Solver lançado sem shell (`cbm_run`, `posix_spawn`), com o status de saída verificado | O original usava `system()`, sem checar erro, e ignorava falhas do Linkern. |
| Leitura do tour: Linkern (lista de arestas) ou LKH (`TOUR_SECTION`), com rotação para começar no nó 0 | Suporte ao LKH como solver alternativo, e robustez (§1.3). Com `--algorithm=linkern` a busca é a original. |
| Parâmetros do LKH fixos (`MOVE_TYPE=5`, `PATCHING_C=3`, `PATCHING_A=2`) em `src/lkh_common/lkh_params.h` | Mesmos valores em todos os usos do LKH do projeto. Só vale com `--algorithm=lkh`. |
| Saída em JSON: melhor solução, permutação, valor inicial, histórico de melhorias, tempo até o melhor, chamadas, tempo e tours inválidos do solver, sementes | Registro de métricas dos experimentos. |
| `pi_best[]` mantém a permutação em termos de colunas originais | Necessário para gravar a solução. Não é lido pela busca. |
| Recontagem de blocos no fim contra a matriz original (`orig`) e verificação de que é permutação | O runner repete essa validação de forma independente. |
| `perm[]` removido de `ens()` | O original o preenchia e o ordenava em paralelo a `col[]`, mas nunca o lia. |

### 1.3 Correções de fragilidades do original (sem efeito em casos válidos)

| fragilidade do original | tratamento aqui |
|---|---|
| `small[i]` alocado com `p` inteiros e escrito até o índice `p` (estouro de heap de 1 posição) | Alocado com `p+1`. |
| Buffer de entradas não nulas dimensionado em `0,2·m·n` (estoura acima de 20% de densidade) | Leitura incremental com `realloc`. |
| Assume, sem conferir, que o tour do Linkern começa no nó 0 (descarta a 1ª linha de `tsp.sol`) | Rotação do tour para o nó 0. Resultado idêntico quando o Linkern já começa nele. |
| Se o tour não preserva uma aresta forçada, decodifica uma permutação inválida sem avisar | O passo é rejeitado e contado em `invalid_tours`. Nos resultados já gravados (`outputs/final_ens_ils_lkh_mrns`) o contador é **0** em todas as execuções completas de ENS e ILS. |
| `fscanf` sem checagem, `exit(1)` mudo | Mensagens de erro e saída com status ≠ 0. |

### 1.4 Orçamento de tempo (o único ponto que pode afetar a qualidade, e só quando o tempo esgota)

O original não tem limite de tempo: roda sempre `NB_ITER = 500` iterações e o Linkern sem limite. Aqui:

* o laço para ao atingir `--timeLimit` (checado entre iterações), com `stop_reason = "time_limit"`;
* cada chamada do Linkern recebe `-t` com o tempo restante (ou `TIME_LIMIT`, no LKH).

**Justificativa:** o experimento impõe 1 h por execução (limite duro de 2 h). **Impacto:** em instâncias grandes o ENS pode fazer menos de 500 iterações, ou ter o Linkern interrompido. Isso é registrado por execução (`method_time_limit_reached`, `tsp.time_limit_hits`), e esses resultados devem ser lidos como "ENS com 1 h", não como "ENS com 500 iterações". Em execuções sem limite ativo, a busca é a original.

### 1.5 Divergência entre parâmetros do artigo e do código: **alterada**

| parâmetro | artigo | código original | este repositório |
|---|---|---|---|
| Número de submatrizes *p* | **n/10** (§3.3: "p = n/10 is a good compromise"; "TSPs with 201 cities for the largest instances with n = 1000") | `RATIO 5` → p = n/5 (TSPs de 401 cidades para n = 1000) | **`RATIO 10`** → p = n/10 |
| `NB_ITER` | 500 (§3.3) | 500 | 500 (`--iterations`) |
| Partida | duas versões; a usada nas comparações parte do tour do Linkern (§2.7, §3.3) | parte do tour do Linkern | igual |

**Por que alterar:** custo de implementação zero (uma constante) e o artigo é explícito, em duas passagens, sobre n/10 e sobre as 201 cidades. O código usa `nbcol = n / RATIO` e mantém `nbcol+1` pontos de corte, o que resulta em exatamente `p = n/RATIO` submatrizes e `2p+1` cidades no TSP. Com `RATIO = 10` e n = 1000 dá 201, o valor do artigo.

**Consequências:**

* TSPs menores: cada iteração fica mais barata (o custo de montar as distâncias cai com p², o do Linkern com o tamanho do TSP). A vizinhança por iteração é menor, como no artigo.
* Os resultados gravados em `outputs/` foram obtidos com `RATIO 5` e **não são comparáveis** com os do ENS atual. O experimento interrompido não é retomável de qualquer forma (o plano mudou).
* O JSON registra `parameters.ratio`, então a configuração fica auditável.

### 1.6 Critérios do artigo que o código **não** implementa (só relatados)

| critério | o que o artigo diz | situação |
|---|---|---|
| **Regra determinística de corte** (§2.4, §2.6) | Em iterações **pares**, a matriz é cortada nos *p−1* pares de colunas adjacentes de maior distância (a distância entre colunas adjacentes da melhor solução atual), sem criar submatriz de uma só coluna. Só em iterações **ímpares** os cortes são aleatórios. | **Não implementado**, nem no código original: todas as iterações usam cortes aleatórios. O ENS daqui é a variante "sempre aleatório". O artigo diz que a regra determinística é intuitivamente a mais apropriada e a aleatória serve para escapar de ótimos locais; portanto os resultados podem diferir dos do artigo (Tab. 2). Não foi implementado por decisão do critério 2. |
| Distribuição dos cortes aleatórios | "Selecionar aleatoriamente p−1 posições de corte, sem submatrizes unitárias" | O código sorteia `2p+1` posições distintas, ordena e usa só as de índice ímpar. Isso garante peças com ≥ 2 colunas, mas a distribuição não é a uniforme sobre os subconjuntos de *p−1* posições. É a escolha do autor no código; mantida. |
| Valor de *M* (aresta forçada) | "M é um inteiro positivo suficientemente grande"; o exemplo usa 200 | O código fixa `M = −1000`. O artigo não dá um valor geral, então não houve o que alinhar. **Atenção:** *M* precisa superar as distâncias de Hamming (até o número de linhas *m*). Com *m* e densidade altos (por exemplo 5000 linhas a 10%, distância média ≈ 900) o valor fixo pode ficar apertado. O contador `invalid_tours` revela quando isso ocorre. Recomendação: tornar *M* adaptativo (acima do maior peso) caso apareçam tours inválidos. |

---

## Parte 2. ILS

O ILS foi revisado ponto a ponto contra o Algoritmo 5 e os Algoritmos 2, 3 e 4 do artigo.

### 2.1 O que já está conforme

| componente do artigo | situação em `src/ils/ils.cpp` |
|---|---|
| Matriz `W` de Hamming (n+2)×(n+2) com colunas nulas 0 e n+1 (Eq. 2) | `buildW()` |
| Solução inicial = tour do Linkern sobre `W`, sem os nós 0 e n+1 (§5.1) | `initialSolution()` |
| Alg. 5: LS com `Best_Insertion` (Alg. 2), depois `Submatrices_Moving` (Alg. 3), atualização de π*, perturbação (Alg. 4), recontagem exata de blocos | laço principal de `solve()`; uma passada de cada por iteração |
| `Best_Insertion`: primeira melhoria; casos k<j e k>j; δ = w_ab + w_bc − w_ac − w_db − w_be + w_de; reinício do varrimento após cada melhoria; `nb1 ← nb1 − δ/2` | `bestInsertion()` confere termo a termo |
| `Submatrices_Moving`: TSP de 2p+1 cidades, extremos de cada submatriz ligados por aresta forçada, submatrizes ≥ 2 colunas | `submatricesMoving()`; a aresta forçada usa peso 0 e as demais `BIGM + w`, o que é equivalente a −M (todo tour tem o mesmo número de arestas não forçadas) e evita pesos negativos |
| Perturbação (Alg. 4): para cada par, com x ~ U[0,1]: se x ≤ φ e w ≥ V então w−V, senão se x > 1−φ então w+V; depois 2-opt sobre `W'` | `perturb()` idêntico |
| Perturbação aplicada metade das vezes à melhor solução e metade à atual (§5.4) | iteração par parte de π*, ímpar da atual |
| Critério de parada: NBITER fixo = 24 | `--iterations` (24) |
| Cronograma de *p* (§6.3): n/5 por 6 iterações, n/10 por 6, n/20 por 12 | `getP()` |
| φ = 0,2 e V = 1 (Tab. 3, densidade 2%) | padrões do código e do runner |
| Solver TSP: Linkern | Linkern (ou LKH por `--algorithm`) |

### 2.2 Correções feitas

| item | antes | agora | fonte no artigo |
|---|---|---|---|
| Número de cortes em `Submatrices_Moving` | **p** cortes, ou seja, p+1 submatrizes e TSP de 2p+3 cidades | **p−1** cortes: p submatrizes, TSP de 2p+1 cidades | O artigo fala em "TSP on 2p+1 cities" (§5.5), em "2p+1 = 4001 cities" para n = 10000 e p = n/5 (§6.3), e o exemplo de p = 3 (Fig. 3) separa duas vezes (7 nós). O texto do Alg. 3 diz "select p pairs", o que contradiz o próprio exemplo; foi seguida a versão coerente com a contagem de cidades. |
| 2-opt da perturbação | só revertia trechos com `j ≥ i+2`, excluindo a troca de duas colunas adjacentes | considera todos os pares de arestas (`j ≥ i+1`) | O artigo define o 2-opt pela reversão de qualquer trecho (distância j−k+1 ≥ 2, §5.4, inclusive a troca de duas colunas, que tem distância 2) |

Ambas as correções são de custo zero. Teste de fumaça com Linkern: `a1` (ótimo 210) e `d1` (ótimo 491) são alcançados em 24 iterações, `invalid_tours = 0`, solução validada.

### 2.3 Pontos em que o artigo é ambíguo e o código segue uma leitura

| ponto | leitura adotada |
|---|---|
| Alg. 2, caso k>j: o laço do pseudocódigo termina em `k ≤ n`, o que não inclui inserir a coluna *depois* da última | O código inclui essa posição (n+1 posições de inserção, como diz o texto da §5.2.1 e como o caso k<j, que inclui a frente). É um superconjunto da vizinhança do pseudocódigo. |
| Qual metade das iterações perturba a melhor solução | Pares (começando em 0) perturbam π*. O artigo só diz "metade e metade". |
| Desempate entre distâncias adjacentes iguais em `Submatrices_Moving` | Ordem decrescente de (distância, posição). O artigo não define. |
| Aceitação em `Submatrices_Moving` | Aceita só se o novo número de blocos é estritamente menor. O artigo diz "atualiza a melhor solução". Como o ótimo do TSP contém a configuração atual, a diferença é só em empates. |
| 2-opt: primeira ou melhor melhoria | Primeira melhoria (o artigo diz "simple 2-opt"). |

### 2.4 Critérios do artigo que o código **não** implementa (só relatados)

| critério | o que o artigo diz | situação |
|---|---|---|
| **V e φ dependem da densidade** (Tab. 3, §6.3) | V = 1 para 2% e V = 2 para 5%, φ = 0,2 nos dois. O artigo diz que dependem da densidade da matriz | O ILS usa V = 1 e φ = 0,2 para qualquer instância (parâmetros fixos no runner). Escolher V pela densidade exigiria ler a densidade no ILS ou passar parâmetros por instância, e o artigo **não define** V para 10% (as instâncias a–i) nem para densidades fora de 2% e 5%. Não implementado. |
| Parâmetro *p* "específico do problema" | O artigo trata *p* como parâmetro e adota o cronograma n/5, n/10, n/20 | Mantido o cronograma. Ele é absoluto: com `--iterations ≠ 24` as faixas continuam nas iterações 6 e 12. |
| Ordem de grandeza do tempo | Cerca de metade do tempo no Linkern inicial e metade na melhoria (§6.4) | Resultado do experimento, não uma regra do algoritmo. |

### 2.5 Mesma ressalva de orçamento de tempo do ENS

O ILS também limita cada chamada do Linkern ao tempo restante e para o laço ao atingir `--timeLimit`. Vale a leitura de §1.4: com limite ativo, é "ILS com 1 h".

---

## Parte 3. Impacto nos experimentos

* ENS: `RATIO` 5 → 10 e ILS: p−1 cortes e 2-opt completo mudam os resultados em relação aos dados gravados em `outputs/final_ens_ils_lkh_mrns`, que foram obtidos com o código anterior. Execuções novas precisam de um experimento novo (o fingerprint do plano já mudou com a remoção do CBMLKH).
* Para a tese, a tabela de metodologia deve declarar: ENS com p = n/10, cortes sempre aleatórios (sem a regra par/ímpar do artigo); ILS com o cronograma n/5, n/10, n/20, V = 1 e φ = 0,2 para todas as densidades.
