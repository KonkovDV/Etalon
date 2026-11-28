# Воспроизводимость: опубликованный прогон против прогона на раннере GitHub Actions

A — эталонный прогон из `docs/results/reference` (4 потока). B — прогон с нуля на раннере GitHub Actions
(`.github/workflows/pipeline.yml`, ubuntu-24.04, AMD EPYC 9V74, 4 vCPU, AVX-512BW): образ собран на раннере
вместе с тестами htslib, samtools и bcftools, fastp собран из исходников тега v1.4.0 (в прогоне A — официальный
статический бинарник, [D-24](../DEBUGGING.md#d-24)), данные скачаны заново (`make data`), 4 потока.
Таблица перенесена из журнала прогона [46171871095](https://github.com/KonkovDV/Etalon/actions/runs/46171871095),
шаг «Same result as the published reference run» (`scripts/check_against_reference.sh`).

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
