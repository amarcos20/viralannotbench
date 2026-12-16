# ViralAnnotBench: o que se sabe sobre anotar proteínas de fagos, e o que custa

Estudo, fechado, sobre a anotação funcional de proteínas de bacteriófagos (nove categorias PHROG) com homologia, estrutura e modelos de linguagem de proteínas. Parte da evidência publicada, junta-lhe medições feitas aqui em CPU, e responde a uma pergunta prática: **onde é que um modelo de linguagem acrescenta algo à homologia, e a que custo?**

Não é um benchmark novo de grande escala. Um benchmark com partições por identidade, baselines estruturais e auditoria de contaminação exigiria GPU e semanas; ficou fora de propósito, e o estudo diz o que a evidência existente permite concluir sem ele.

## Resposta curta

Numa amostra de 1000 proteínas PHROG com a família inteira retirada da referência:

![Resumo da fase 1](results/fig_phase1_summary.png)

| Método | Cobertura | Exatidão (global) | F1 macro |
|---|---|---|---|
| Classe maioritária | 1,00 | 0,26 | — |
| DIAMOND, melhor hit | 0,48 | 0,40 (0,84 nas que anota) | 0,44 |
| Sonda linear sobre ESM-2 8M | 1,00 | 0,47 | 0,37 |
| Sonda linear sobre ESM-2 35M | 1,00 | 0,53 | 0,44 |
| Sonda linear sobre ESM-2 150M | 1,00 | 0,55 | 0,45 |
| **DIAMOND onde anota, sonda 150M no resto** | 1,00 | **0,64** | **0,57** |

1. **A homologia é precisa mas deixa metade por anotar.** Mesmo sem a família, o DIAMOND anota 482 de 1000 proteínas e acerta 83,8% delas.
2. **Uma sonda linear sobre embeddings pequenas já vale nas restantes.** Nas 518 proteínas que o DIAMOND não anota, a sonda do ESM-2 150M acerta 46% (35M: 44%, 8M: 39%), contra 26% de quem prevê sempre a classe maioritária.
3. **O ganho vem da combinação, não da substituição.** Onde o DIAMOND responde, responde melhor (84% contra 65% da sonda); a combinação sobe o F1 macro de 0,44 para 0,57.
4. **O custo cresce muito mais depressa do que o ganho.** Em 16 threads de CPU, 50 mil proteínas levam cerca de 0,7 h com o 8M, 2,2 h com o 35M e 7,2 h com o 150M. De 8M para 150M o custo multiplica por 10 e a exatidão sobe de 0,47 para 0,55.

## O universo de proteínas

Cada ponto é uma proteína da amostra, projetada com t-SNE a partir das embeddings do ESM-2 150M (`python eval/embedding_maps.py`).

![Universo de proteínas por categoria](results/fig_map_categories.png)

As caudas formam uma ilha clara e os "moron" um grupo à parte; as restantes categorias misturam-se, o que explica que uma sonda linear fique perto de 0,55.

![Onde a homologia falha](results/fig_map_homology.png)

Verde: o DIAMOND acerta; vermelho: erra; azul e cinzento: sem hit, com a sonda a acertar ou a errar. A homologia falha em todo o mapa, não só numa região, e a sonda recupera cerca de metade das proteínas sem hit.

![Matriz de confusão](results/fig_confusion.png)

## O que a literatura acrescenta

Números dos próprios artigos; não são comparáveis entre si (etiquetas, partições e métricas diferem) e só se usam para situar o resultado acima.

| Trabalho | Princípio | O que reporta | Limite que os autores ou a leitura dão |
|---|---|---|---|
| [Pharokka](https://pmc.ncbi.nlm.nih.gov/articles/PMC9805569) | MMseqs2 e, a partir da v1.4, HMM (PyHMMER) contra PHROG | Em 673 genomas crAss-like, o modo Prodigal meta demora 11,9 min contra 252 min do Prokka com PHROG | Homologia: o que não tem família conhecida fica por anotar |
| [Phold](https://pmc.ncbi.nlm.nih.gov/articles/PMC12774648) (NAR 2026) | ProstT5 converte a sequência em 3Di e o Foldseek procura em mais de 1,36 milhões de estruturas de fagos | Anota mais de 50% dos genes de um fago médio; mais sensível do que as abordagens por homologia de sequência; quase tão sensível com ProstT5 como com estruturas previstas | Não consegui ler o texto completo (acesso bloqueado): números por categoria não verificados |
| [Flamholz, Biller e Kelly](https://pmc.ncbi.nlm.nih.gov/articles/PMC11311208) (Nat Microbiol 2024) | Embeddings de um modelo de linguagem (Transformer BFD) + rede densa de 3 camadas | AUROC 0,90 e AUPRC 0,62 em validação cruzada por famílias PHROG; F1 ponderado de 0,85 numa validação externa (EFAM) | As etiquetas da validação externa vêm de HMMs, por isso o 0,85 mede concordância com a homologia; sem comparação numérica direta com HMM |
| [Phynteny](https://www.biorxiv.org/content/10.1101/2025.07.28.667340) (bioRxiv 2025) | ESM-2 + sintenia (ordem dos genes) + anotações PHROG vizinhas | AUC acima de 0,84 e AP acima de 0,45 nas nove categorias; +14% de genes anotados em genomas de isolados | Treinado em 289 106 genomas numa máquina com 8 GPU; categorias largas; as piores são "moron" e "other" |
| [PhaGO / GOPhage](https://arxiv.org/html/2408.06402v1) | ESM-2 + contexto genómico, termos GO | Não verifiquei os números | Alvo diferente (GO, não categorias PHROG) |
| [Evo 2](https://huggingface.co/datasets/arcinstitute/opengenome2) | Modelo de DNA treinado em 8,8 biliões de pb (OpenGenome2) | Os vírus de eucariotas foram excluídos do treino; os fagos (IMG/VR) não | Os fagos estão provavelmente no pré-treino: a contaminação tem de ser auditada antes de confiar numa avaliação com PHROG |

O padrão que se repete é o mesmo da medição local: os modelos de linguagem **complementam** a homologia nas proteínas sem família conhecida (Flamholz: "suplementam" os HMMs; Phynteny: sobe a fração anotada), e o contexto (sintenia) e a estrutura (Phold) acrescentam mais do que aumentar o modelo.

## Conclusões

- Para anotar proteínas de fagos com poucos recursos, a ordem razoável é **homologia primeiro, modelo pequeno depois**. Um ESM-2 8M a 35M com uma sonda linear já recupera a maior parte do ganho a uma fração do custo.
- Os modelos maiores não se justificam na CPU: 7 h por 50 mil proteínas para 8 pontos percentuais de exatidão sobre o 8M.
- Para ir além das categorias largas, a evidência aponta para estrutura (Phold) e contexto genómico (Phynteny), não para escala.
- Qualquer avaliação com o Evo 2 ou com modelos que viram o PHROG no treino tem de separar o que foi memorizado do que foi generalizado.

## Limites

- **Uma amostra de 1000 proteínas** (uma por cluster PHROG, semente 42). Os intervalos de confiança são largos: com 1000 proteínas a incerteza de uma exatidão perto de 0,5 é de cerca de ±3 pontos percentuais.
- **A validação cruzada da sonda não estratifica por identidade.** Nenhuma partição contém dois membros do mesmo cluster, mas clusters diferentes podem ser homólogos remotos, o que favorece a sonda. A comparação com o DIAMOND é de viabilidade, não de generalização a famílias novas.
- **Não corri Phold, Pharokka nem HMMs.** Os números destes vêm dos artigos e não se comparam com os meus.
- **Categorias PHROG são largas** e uma delas ("other") é residual; a exatidão não diz nada sobre a função específica.
- **Contaminação não auditada.** Não há forma de saber que proteínas desta amostra estavam no pré-treino do ESM-2.

## Reproduzir

```bash
conda env create -f environment.yml   # versões fixadas em environment.lock.txt
conda activate viralannotbench
python bench/prepare_phase1.py                    # 1000 proteínas PHROG + referência DIAMOND
python bench/phase1_feasibility.py --warmup       # tempo, RAM e cache do ESM-2 8M/35M/150M
python methods/diamond.py build --faa data/raw/phrog/reference_minus_sample.faa --db results/diamond/phrog_ref.dmnd
python methods/diamond.py predict --fasta data/splits/phase1/sample.faa --db results/diamond/phrog_ref.dmnd --out results/diamond/phase1_pred.csv
python eval/score_predictions.py --pred results/diamond/phase1_pred.csv
python eval/probe_phase1.py                       # sondas lineares sobre as embeddings em cache
python eval/make_figures.py
python eval/embedding_maps.py                     # mapas t-SNE e matriz de confusão
```

Os dados do PHROG (v4) vêm de https://phrogs.lmge.uca.fr/ e descarregam-se para `data/raw/phrog/`. Hardware: AMD Ryzen 7 7730U, 16 threads, 12 GB de RAM, sem GPU. A arquitetura está em [`ARCHITECTURE.pdf`](ARCHITECTURE.pdf).

## O que aprendi

- **O custo é parte do resultado.** Um estudo que só mede exatidão favorece sempre o modelo maior.
- **Cobertura e exatidão têm de vir separadas.** Um método que só responde quando tem a certeza parece excelente; por isso o formato comum permite `unannotated` e a métrica inclui a cobertura.
- **Retirar o cluster inteiro da referência é o mínimo.** Sem isso a homologia vê o mesmo cluster dos dois lados e ganha por memória.
- **Combinar é mais honesto do que competir.** A pergunta útil não é "quem ganha", é "em que proteínas cada método responde bem".
- **Ler a literatura com a pergunta "contra o quê?".** O 0,85 de F1 do Flamholz é contra etiquetas derivadas de HMMs; só se percebe isso lendo a validação.
