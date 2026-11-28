# Воспроизводимость: опубликованный прогон против второго прогона на раннере GitHub Actions

A — эталонный прогон из `docs/results/reference` (4 потока). B — прогон с нуля на раннере GitHub Actions
с процессором другого производителя, чем в [первом прогоне на раннере](reproducibility_github_actions.md)
(`.github/workflows/pipeline.yml`, ubuntu-24.04, Intel Xeon 6975P-C, AVX-512): образ собран на раннере заново
вместе с тестами htslib, samtools и bcftools, fastp собран из исходников тега v1.4.0, данные скачаны заново
(`make data`), 4 потока. Таблица — из файла `reference_check.md` артефакта `hg002-run` прогона
[46173092508](https://github.com/KonkovDV/Etalon/actions/runs/46173092508) (`scripts/check_against_reference.sh`).

| уровень | A | B | совпадает |
|---|---|---|---|
| VCF, байты (sha256) | `2c6adc6ca3320268` | `2c6adc6ca3320268` | да |
| VCF, записи | `1a0450051c15e5fb` | `1a0450051c15e5fb` | да |
| BAM, выравнивания | `cd23cd354499311a` | `cd23cd354499311a` | да |
| hap.py giab_v5.0q | `3bb840519f543e94` | `3bb840519f543e94` | да |
| hap.py giab_v4.2.1 | `e471449791a5059e` | `e471449791a5059e` | да |
| BAM, заголовок | `336a2c2433754a68` | `336a2c2433754a68` | да |
| BAM, байты (sha256) | `bb9c671217417207` | `bb9c671217417207` | да |

**Итог: VCF и BAM побайтно одинаковые.**

В том же прогоне второй запуск на 2 потоках совпал с первым по VCF, записям BAM и итогам hap.py; заголовок
и байты BAM отличаются строкой `@PG … -t N`, как в [threads_4_vs_2](reproducibility_threads_4_vs_2.md).
