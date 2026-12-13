# ViralAnnotBench

Benchmark independente de anotação funcional de proteínas de bacteriófago (categorias PHROG):
homologia vs. estrutura vs. modelos de linguagem, na mesma grelha.
Três eixos: divergência, custo computacional (CPU), contaminação de pré-treino.

Interface comum dos métodos: FASTA -> CSV (protein_id, predicted_category, confidence, runtime_seconds).

A arquitetura do benchmark (diagrama a preto e branco e a justificação de cada etapa) está em [`ARCHITECTURE.pdf`](ARCHITECTURE.pdf).

## Estrutura
- data/raw/ descarregado, nunca editado
- data/splits/ partições por divergência, congeladas
- embeddings/ caches .h5, um por modelo
- methods/ um wrapper por ferramenta
- eval/ métricas (`score_predictions.py`), probes, estratificação
- contamination/ auditoria de sobreposição
- bench/ tempo e memória
- results/ saídas versionadas
- workflow/ Snakemake ou Nextflow

## Ambiente
```
conda env create -f environment.yml   # versões fixadas em environment.lock.txt
conda activate viralannotbench
```
Só CPU. Para GPU, instalar torch com CUDA no lugar do wheel CPU (ver environment.yml).

## Fase 1 (viabilidade)
```
python bench/prepare_phase1.py                       # amostra de 1000 proteínas PHROG + referência DIAMOND
python bench/phase1_feasibility.py --warmup          # ESM-2 8M/35M/150M/650M: tempo, RAM, cache, extrapolação
python bench/phase1_feasibility.py --models 650M --warmup --device cuda   # na máquina com GPU
python methods/diamond.py build --faa data/raw/phrog/reference_minus_sample.faa --db results/diamond/phrog_ref.dmnd
python methods/diamond.py predict --fasta data/splits/phase1/sample.faa --db results/diamond/phrog_ref.dmnd --out results/diamond/phase1_pred.csv
```
Os dados do PHROG (v4) vêm de https://phrogs.lmge.uca.fr/ e descarregam-se para data/raw/phrog/ (FAA_phrog.tar.gz e phrog_annot_v4.tsv).

Hardware: AMD Ryzen 7 7730U with Radeon Graphics, 16 threads, 12 GB RAM.

## Resultados da fase 1 (viabilidade)

Amostra de 1000 proteínas PHROG (uma por cluster, semente 42), com o cluster inteiro retirado da referência. Isto é uma leitura de viabilidade, não o benchmark final: só há um critério de divergência e os parâmetros do DIAMOND são os do wrapper.

**Custo do ESM-2 em CPU** (16 threads, 12 GB de RAM; `results/phase1_feasibility.json`):

| Modelo | Proteínas/s | RAM de pico | Extrapolação para 50 mil proteínas |
|---|---|---|---|
| ESM-2 8M | 18,0 | 0,7 GB | cerca de 45 min |
| ESM-2 35M | 6,2 | 0,9 GB | cerca de 2,2 h |
| ESM-2 150M | 1,9 | 1,4 GB | cerca de 7,2 h |

**DIAMOND (melhor hit, `python eval/score_predictions.py --pred results/diamond/phase1_pred.csv`):** anota 482 de 1000 proteínas (cobertura 0,48), acerta 83,8% das que anota, 40,4% no total e F1 macro de 0,44. Mesmo com a família retirada há homologia remota suficiente para anotar quase metade, e quando anota acerta quase sempre. O que um modelo de linguagem tem de mostrar é valor nas proteínas que o DIAMOND deixa por anotar, sem perder a precisão onde ele já funciona.

## O que aprendi

- **O custo é parte do resultado.** O 150M já faz menos de 2 proteínas por segundo em CPU, o que dá horas para 50 mil proteínas. Um benchmark que só mede exatidão favorece sempre o modelo maior.
- **Cobertura e exatidão têm de vir separadas.** Um método que só responde quando tem a certeza parece excelente em exatidão. Por isso o formato comum permite `unannotated` e a métrica inclui a cobertura.
- **Retirar o cluster inteiro da referência é o mínimo.** Sem isso, a homologia vê o mesmo cluster dos dois lados e ganha por memória. A estratificação por identidade (fase 2) mede onde cada método deixa de funcionar.
- **Definir a interface primeiro poupa trabalho depois.** O formato FASTA para CSV com tempo por corrida faz com que juntar um método seja escrever um wrapper.

## Próximos passos

Lista completa e ordenada em [`NEXT_STEPS.md`](NEXT_STEPS.md). Resumo:

1. Correr o ESM-2 650M na máquina com GPU e testar o 3B em fp16.
2. Pesquisar benchmarks equivalentes (bioRxiv, GitHub) antes de avançar, para não repetir trabalho.
3. Fase 2: partições por identidade ao nível do cluster (MMseqs2 ou CD-HIT), congeladas, e pré-registo antes de correr qualquer método neural.
4. Baselines clássicos (PyHMMER, Pharokka, Phold) e probes lineares sobre as embeddings já em cache.
5. Auditoria de contaminação com o subconjunto de fagos do OpenGenome2.
