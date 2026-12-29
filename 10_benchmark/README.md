# PlantQTLdb Assistant benchmark

This directory contains the questions, complete responses, scores, scoring rubric and evaluation prompts for the PlantQTLdb Assistant benchmark.

## Evaluation design

### Questions and task categories

The benchmark contains **300 questions**: **150 for rice** and **150 for *Arabidopsis thaliana***. Each of the six task categories contains **50 questions**, with **25 per species group**:

- **Gene function:** biological functions and mechanisms of individual genes.
- **Gene annotation:** gene identifiers and reference-genome annotations.
- **Molecular regulation:** molecular phenotypes, including gene expression, and their genetic regulation.
- **Variant analysis:** genetic variants and evidence at associated loci.
- **Candidate gene prioritization:** selection and ranking of candidate genes using genetic and functional evidence.
- **Hypothesis evaluation:** assessment of the evidence supporting a biological explanation or hypothesis.

The repeated evaluations used a fixed subset of **30 questions**, with 15 questions per species group and five per task category. The `Repeat subset` column in [questions.tsv](questions.tsv) identifies them.

### Systems and resource comparison

**Ten system configurations** were evaluated in the primary benchmark:

- **Full PlantQTLdb Assistant** used the full set of resources and tools.
- **Literature-only Assistant** used only the literature-derived knowledge graph (KG).
- **Local KG Assistant** used the local literature and multi-omics KG and PlantQTLdb's local retrieval tools. External retrieval and analysis tools were disabled for this configuration.
- **Seven general-purpose language models:** **GPT-5.6 Sol**, **GLM-5.3**, **DeepSeek V4 Pro**, **DeepSeek V4.1 Flash**, **Kimi K2.5**, **MiniMax M3** and **Qwen-3.8-Flash**.

All three Assistant configurations used **DeepSeek V4.1 Flash**. The [resource comparison](resource_comparison.tsv) compares their scores with those of standalone DeepSeek V4.1 Flash on the same 300 questions.

The comparison reports mean scores and paired differences overall and by task category. The 95% percentile confidence intervals use 10,000 bootstrap samples (seed 20261116), stratified by species group and task category. Each resampled question contributes scores for all four configurations. The differences describe the configurations as evaluated and do not isolate the effect of any single resource.

### Response scoring

We evaluated anonymized responses using **GPT-5.6 Sol** on **five equally weighted dimensions**:

1. **Factual accuracy**
2. **Evidence completeness**
3. **Source traceability**
4. **Hallucination control and calibration**
5. **Synthesis quality**

Each dimension was scored as an integer from **0 to 20**. The five scores were summed to give a **total score of 0–100**. The six task categories describe what the questions ask, whereas the five scoring dimensions assess answer quality across all categories.

The [scoring rubric](scoring_rubric.tsv) defines each dimension and its score bands. The [evaluation prompts](benchmark_evaluation_prompt.md) specify the scoring and evidence-verification procedures. No predefined reference answer is required.

## Final data files

| File | Records | Contents |
| --- | ---: | --- |
| [questions.tsv](questions.tsv) | 300 | Question ID, species group, task category, question text and repeat-subset flag |
| [scoring_rubric.tsv](scoring_rubric.tsv) | 25 | Five score bands for each of five dimensions, with definitions and criteria |
| [benchmark_evaluation_prompt.md](benchmark_evaluation_prompt.md) | — | Scoring and evidence-verification prompts |
| [primary_responses.tsv](primary_responses.tsv) | 3,000 | Complete primary responses |
| [primary_scores.tsv](primary_scores.tsv) | 3,000 | Dimension scores, totals and rationales linked to response IDs |
| [resource_comparison.tsv](resource_comparison.tsv) | 7 | Mean scores and paired differences with 95% confidence intervals, overall and for each of six task categories |
| [repeated_generation_responses.tsv](repeated_generation_responses.tsv) | 600 | Complete responses from generation rounds 2 and 3 |
| [repeated_scoring.tsv](repeated_scoring.tsv) | 900 | Three ratings of each fixed primary response in the repeat subset |
| [repeated_generation_scores.tsv](repeated_generation_scores.tsv) | 900 | One rating per response across three generation rounds in the repeat subset |

### Linking the data files

- **`Question ID`** links each record to the question metadata in `questions.tsv`.
- **`Response ID`** links a score to its complete answer in the response files.
- **`Evaluation ID`** identifies an individual rating.

Generation and scoring rounds are recorded separately. Answers and rationales containing tabs or newlines are quoted using standard TSV/CSV conventions; physical line counts do not equal record counts.

## Repeated evaluations

Both analyses cover all ten configurations and use the same 30 questions.

- **Repeated scoring:** the judge rated each of the 300 primary responses three times, giving 900 evaluations.
- **Repeated generation:** each configuration generated three responses per question. The judge rated each response once, giving 900 evaluations. [primary_responses.tsv](primary_responses.tsv) contains the first-round answers. [repeated_generation_responses.tsv](repeated_generation_responses.tsv) contains the 600 additional answers from rounds 2 and 3.

Round 1 in both score files reuses the primary evaluation, so the two files share **300 evaluations**. These shared records should not be counted as independent repeats.

### Summary measures

- **Mean within-response scoring standard deviation:** the sample standard deviation of the three ratings of each fixed response, averaged across the 30 questions within each configuration.
- **Mean within-question generation standard deviation:** the sample standard deviation of the three response scores for each question, averaged across the 30 questions within each system.

Variation across generation rounds includes both generation and scoring variability.
