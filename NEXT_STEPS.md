# Próximos passos

Estado: fase 1 (viabilidade) feita na CPU para ESM-2 8M/35M/150M e DIAMOND. Resultados no README.

## Em aberto da fase 1
- [ ] Pesquisar benchmarks equivalentes (bioRxiv, GitHub: "viral functional annotation benchmark"). O brief pede-o antes de arrancar.
- [ ] Correr o ESM-2 650M na máquina com GPU (RTX 3070, 8 GB, 16 GB RAM):
      `python bench/phase1_feasibility.py --models 650M --warmup --device cuda`
      Instalar torch com CUDA em vez do wheel CPU (ver environment.yml).
- [ ] Testar o ESM-2 3B em fp16 (cabe em 8 GB só com lotes pequenos; se falhar, Colab/Kaggle com 16 GB).
- [ ] Verificar tamanho e requisitos do LucaVirus e do GOPhage (CPU ou GPU).
- [ ] Confirmar espaço em disco na máquina nova antes de descarregar bases (Phold, Foldseek, contentores).
- [ ] Decidir: repositório público ou privado.

## Decisão antes da fase 2
- [ ] Incluir ou não a identificação de contigs virais no âmbito (atualmente excluída). Rever com os números da fase 1.

## Fase 2 (fundações, ~6 semanas)
- [ ] Partições do PHROG por identidade ao treino (>=90, 70-90, 50-70, 30-50, <30%), ao nível do cluster (MMseqs2 ou CD-HIT), congeladas em data/splits/.
- [ ] Pré-registo (partições, métricas, limiares) publicado no OSF ou no repositório, antes de correr qualquer método neural.
- [ ] Baselines clássicos: PyHMMER, Pharokka; reproduzir números publicados.
- [ ] Wrappers com a interface comum para cada método novo (methods/).
- [ ] Workflow Snakemake ou Nextflow com um comando de ponta a ponta; um contentor por ferramenta.

## Fase 3 (grelha, ~8 semanas)
- [ ] Embeddings na GPU para todos os modelos; probes lineares; métricas por escalão (F1 macro, cobertura, matriz de confusão).
- [ ] Custo: s de CPU por 1000 proteínas, RAM, disco, arranque; Pareto exatidão-custo; ESM-2 quantizado (esm.cpp int8).
- [ ] Falsos positivos explícitos e condição de entradas fragmentadas.
- [ ] Teste temporal e viroma ambiental.

## Fases 4-5
- [ ] Auditoria de contaminação com o subconjunto de fagos do OpenGenome2 (nunca o corpus completo); reanálise da fase 3 sem contaminadas.
- [ ] Escrita e preprint no bioRxiv.
