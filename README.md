# ViralAnnotBench

Benchmark independente de anotação funcional de proteínas de bacteriófago (categorias PHROG):
homologia vs. estrutura vs. modelos de linguagem, na mesma grelha.
Três eixos: divergência, custo computacional (CPU), contaminação de pré-treino.

Interface comum dos métodos: FASTA -> CSV (protein_id, predicted_category, confidence, runtime_seconds).

## Estrutura
- data/raw/ descarregado, nunca editado
- data/splits/ partições por divergência, congeladas
- embeddings/ caches .h5, um por modelo
- methods/ um wrapper por ferramenta
- eval/ métricas, probes, estratificação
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
