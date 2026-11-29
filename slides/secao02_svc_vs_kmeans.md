# Seção 02 — Support Vector Clustering vs. K-Means (Iris)

Tempo total: ~7min20 (limite 7min30). Rótulo dos slides: **SVC VS. K-MEANS**.

| Slide | Título | Figura | Tempo |
|---|---|---|---|
| 1 | O conjunto Iris | `figuras/slide1_iris.png` | 1:00 |
| 2 | K-Means × SVC: o que muda | `figuras/slide2_iris_kmeans_x_svc.png` | 1:20 |
| 3 | Resultado lado a lado | `figuras/slide3_iris_kmeans_svc.png` | 2:00 |
| 4 | Como o SVC chega aos grupos | `figuras/slide4_iris_svc_q.png` | 1:30 |
| 5 | Sensibilidade e conclusão | `figuras/slide5_iris_sensibilidade.png` | 1:30 |

Código: `codigo/comparativo_kmeans_svc.R`.

---

## Slide 1 — O conjunto Iris

**Texto no slide**

- 150 flores, 3 espécies (50 de cada), 4 medidas em cm (sépala e pétala)
- As espécies são usadas só para avaliar o resultado
- Dados centrados + PCA: as 2 primeiras PCs guardam 97,8% da variância
- Setosa isolada; versicolor e virginica se sobrepõem

**Fala (1:00)**

O Iris é o conjunto clássico de Fisher, de 1936: 150 flores, 50 de cada espécie, com quatro medidas em centímetros, que são o comprimento e a largura da sépala e da pétala. As espécies a gente usa só para avaliar; os algoritmos não enxergam esse rótulo. Como todas as medidas estão na mesma unidade, só centralizamos os dados e projetamos nas duas primeiras componentes principais, que guardam quase 98% da variância. Esse é o mesmo pré-processamento do artigo original do SVC. No gráfico já aparecem as duas situações que importam para a comparação: a setosa fica isolada, com um vão claro, enquanto versicolor e virginica se encostam e se misturam um pouco. É um conjunto simples, mas não trivial.

---

## Slide 2 — K-Means × SVC: o que muda

**Figura:** `figuras/slide2_iris_kmeans_x_svc.png` (a tabela abaixo, gerada pelo script)

| | K-Means | SVC |
|---|---|---|
| Ideia | k centróides; cada ponto vai para o mais próximo | menor esfera que engloba os dados no espaço do kernel |
| O que escolher | k (nº de clusters) | q (escala do kernel) e p (fração de outliers) |
| Nº de clusters | definido antes | surge como consequência de q e p |
| Formato dos grupos | convexo (fronteiras retas) | qualquer formato (contornos da esfera) |
| Outliers | todo ponto entra em algum grupo | pontos fora da esfera (BSVs) |
| Solução | depende do sorteio inicial | única para q e p fixos |
| Custo | baixo: ~ n · k por iteração | alto: otimização + teste de todos os pares de pontos |

**Fala (1:20)**

O K-Means procura k centróides que minimizam a soma das distâncias ao quadrado. Cada ponto vai para o centróide mais próximo, então as fronteiras entre os grupos são retas e os grupos são sempre convexos. O SVC, como o Enzo mostrou, procura a menor esfera que engloba os dados no espaço do kernel; os contornos dessa esfera, trazidos de volta para o espaço original, formam os clusters. Na prática, muda o que a gente precisa escolher: no K-Means é o k; no SVC são q e p, e o número de clusters aparece como consequência. O SVC também pode deixar pontos fora da esfera, os BSVs, e a solução é única para q e p fixos, enquanto o K-Means depende da inicialização. O preço é o custo: para rotular os clusters, o SVC testa os segmentos entre todos os pares de pontos.

---

## Slide 3 — Resultado lado a lado

**Figura:** `figuras/slide3_iris_kmeans_svc.png`

**Tabela completa** (mesmos q e p do artigo; entre parênteses, o valor do artigo). No slide vai só o resumo do 3º tópico abaixo; a tabela fica para as perguntas.

| PCs | q | p | Clusters SVC | Erros SVC | ARI SVC | Erros K-Means | ARI K-Means |
|---|---|---|---|---|---|---|---|
| 2 | 6 | 0,6 | 4 | 3 (2) | 0,85 | 17 | 0,72 |
| 3 | 7 | 0,7 | 3 | 4 (4) | 0,92 | 16 | 0,73 |
| 4 | 9 | 0,75 | 3 | 14 (14) | 0,76 | 16 | 0,73 |

Rodapé: *erros = cada cluster recebe a espécie majoritária; ARI = 1 é partição idêntica às espécies, 0 é o acaso. Com 4 PCs = dados originais rotacionados.*

**Texto no slide**

- SVC achou 4 clusters: a virginica foi partida em 2, como no artigo original
- 79 das 150 flores ficaram fora da esfera (BSVs, pontos vazados): o SVC separa pelos núcleos densos
- Com 3 e 4 PCs: SVC com 4 e 14 erros (iguais ao artigo); K-Means com 16 e 16

**Fala (2:00)**

Aqui está o resultado nas mesmas duas PCs. O K-Means com k igual a 3 acerta toda a setosa, mas corta a região de sobreposição com uma reta: 17 flores ficam no grupo errado, com ARI de 0,72. O SVC, com os parâmetros do artigo, q igual a 6 e p igual a 0,6, erra só 3 e chega a um ARI de 0,85. Dois detalhes chamam atenção. Primeiro, ele encontrou quatro clusters, porque a virginica foi partida em duas, exatamente como o artigo relata. Segundo, p igual a 0,6 quer dizer que até 60% dos pontos podem ficar fora da esfera. Aqui, 79 das 150 flores são BSVs, os pontos vazados, e só depois são atribuídas ao cluster mais próximo. Ou seja, o SVC separa as espécies pelos seus núcleos densos. Na tabela repetimos o experimento com três e quatro PCs: os números batem com o artigo, 4 e 14 erros. Com as quatro dimensões o SVC piora bastante, enquanto o K-Means fica estável, que é o efeito que a Lívia vai mostrar na parte de dimensionalidade.

---

## Slide 4 — Como o SVC chega aos grupos

**Figura:** `figuras/slide4_iris_svc_q.png`

**Texto no slide**

- q pequeno: um cluster só; ao aumentar q, a esfera vai se dividindo
- Sem outliers: só a setosa se separa (ARI 0,57)
- Com p = 0,6: só numa faixa estreita e instável (q de 5 a 8) o SVC supera o K-Means

**Fala (1:30)**

Mas como chegar em q igual a 6 e p igual a 0,6? O SVC funciona de forma divisiva: com q pequeno está tudo num cluster só, e conforme q aumenta os contornos vão se dividindo. Na linha cinza, sem outliers, a setosa se separa logo, por volta de q igual a 0,5. Só que versicolor e virginica nunca se separam direito: quando o contorno finalmente quebra, ele só solta pedacinhos, e o ARI não passa de 0,57. Na linha azul, com p igual a 0,6, aparece uma faixa pequena, com q entre 5 e 8, em que o SVC passa o K-Means, a linha vermelha, e mesmo dentro dela o resultado oscila. Fora dessa faixa ele volta a cair. Então o número de clusters não é escolhido diretamente, mas depende muito de onde a gente para o q.

---

## Slide 5 — Sensibilidade e conclusão

**Figura:** `figuras/slide5_iris_sensibilidade.png`

**Texto no slide**

- SVC supera o K-Means em 25 de 88 pares (q, p), todos com p ≥ 0,4; sem rótulos, achar essa região é difícil
- K-Means: um parâmetro (k), estável com nstart = 20, roda em ~2 ms (SVC: 0,1 a 0,5 s)
- Iris tem grupos compactos: o K-Means basta. Formatos curvos → SVC (próxima seção)

**Fala (1:30)**

Generalizando, no mapa da esquerda testamos 88 combinações de q e p. O SVC só supera o K-Means em 25 delas, e todas com p de pelo menos 0,4, ou seja, tratando no mínimo 40% das flores como outliers. Com p até 0,3 ele nunca passa de 0,57. E só sabemos onde fica essa região boa porque temos as espécies; num problema real de clusterização, sem rótulos, achar esse ponto é bem mais difícil. O K-Means tem um botão só, o k. Com k igual a 3 e várias inicializações o resultado é estável; com um único início, 17% das vezes ele cai num mínimo local. Conclusão: no Iris, que tem grupos compactos, o K-Means entrega um bom resultado com pouco esforço e roda dezenas a centenas de vezes mais rápido. O SVC compensa quando o formato dos grupos não é convexo, e é esse cenário que o Guilherme vai mostrar agora.

---

## Possíveis perguntas

- **Por que não padronizar as variáveis?** Todas estão em cm, e o artigo só centralizou. Padronizando, a largura da sépala, que separa pouco, ganha o mesmo peso das medidas da pétala, e o ARI do K-Means cai de 0,73 para 0,62 (com as 4 variáveis).
- **Por que tantos outliers (p = 0,6)?** Versicolor e virginica se misturam nas bordas. Sem BSVs, a esfera precisa cobrir a zona de mistura e não separa as duas. Com BSVs, ela descreve só os núcleos, e as bordas são atribuídas depois ao vizinho mais próximo.
- **Como escolher q sem rótulos?** O artigo sugere começar em q = 1 / max‖xᵢ − xⱼ‖² e ir aumentando aos poucos, acompanhando como os clusters se dividem. Na prática, costuma-se procurar faixas de q em que o número de clusters fica estável.
- **Por que o ARI e os erros às vezes discordam?** O ARI penaliza clusters a mais (a virginica partida em 2); a contagem de erros, não.
- **Como o SVC foi implementado?** One-class SVM do pacote kernlab (com kernel gaussiano equivale à menor esfera, com ν = p) + rotulagem do artigo: dois pontos ficam no mesmo cluster se os 20 pontos amostrados no segmento entre eles estão dentro da esfera; os clusters são as componentes conexas, e os BSVs vão para o cluster do vizinho mais próximo.

## Referências (já no slide de Referências do deck)

- Fisher, R. A. (1936). The use of multiple measurements in taxonomic problems. *Annals of Eugenics*, 7(2), 179–188.
- Hubert, L., & Arabie, P. (1985). Comparing partitions. *Journal of Classification*, 2(1), 193–218.
- MacQueen, J. (1967). Some methods for classification and analysis of multivariate observations. In *Proceedings of the Fifth Berkeley Symposium on Mathematical Statistics and Probability* (Vol. 1, pp. 281–297). University of California Press.

## Como reproduzir

Na raiz do repositório (pacotes `kernlab` e `mclust`):

```
Rscript codigo/comparativo_kmeans_svc.R
```

Leva menos de 1 minuto, gera as 5 figuras em `figuras/` e imprime as tabelas usadas nos slides 3 a 5.
