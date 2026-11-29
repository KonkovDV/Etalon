# hg002-mini-wgs — one entry point for every routine action. `make help` lists them.
SHELL := /bin/bash
.ONESHELL:
.SHELLFLAGS := -euo pipefail -c
.DEFAULT_GOAL := help

TOOLS_IMAGE  ?= hg002-mini/tools:1.0.0
RNASEQ_IMAGE ?= hg002-mini/rnaseq:1.0.0
FASTP_ISIZE_IMAGE ?= hg002-mini/fastp-isize:1.4.0
HAPPY_IMAGE  ?= quay.io/biocontainers/hap.py@sha256:d63b963a6cb01b4830393b22369e7b91d298e4156dde353739e74e4cfa4f96d0
THREADS      ?= 4
OUT          ?= results/run
# dataset of `make data`: config/dataset.env is HG002; config/dataset-hg003.env with DATA_DIR=data/hg003 is HG003
DATASET_ENV  ?= config/dataset.env
DATA_DIR     ?= data
RNASEQ_OUT   ?= results/rnaseq
# Subread source (SourceForge): fetched by scripts/fetch_source.sh, not by ADD (D-19)
SUBREAD_SHA256 := 6392d7c66831cdd767e58251892a79a51b6fab8ed0ba9671ad5e85ff1ab01eaa
SUBREAD_PATH   := project/subread/subread-2.1.1/subread-2.1.1-source.tar.gz
# Extra `docker run` / `docker build` flags, e.g. for a corporate proxy:
#   DOCKER_RUN_OPTS='--network host -e https_proxy -e CURL_CA_BUNDLE=/ca.crt -v /etc/ssl/ca.crt:/ca.crt:ro'
DOCKER_RUN_OPTS   ?=
DOCKER_BUILD_OPTS ?=
# Network that re-signs TLS with its own root certificate (TLS inspection, a
# national root CA): `make image data EXTRA_CA=/path/to/ca.pem` with https_proxy set.
# The build gets the root as a BuildKit secret (never stored in a layer), the data
# step gets it read-only for curl and htslib. See docs/OFFLINE.md.
EXTRA_CA ?=
ifneq ($(strip $(EXTRA_CA)),)
CA_FILE := $(abspath $(EXTRA_CA))
DOCKER_BUILD_OPTS += --network host --secret id=extra_ca,src=$(CA_FILE) \
  --build-arg SNAPSHOT_URL=https://snapshot.debian.org \
  --build-arg https_proxy --build-arg HTTPS_PROXY \
  --build-arg no_proxy=localhost,127.0.0.1 --build-arg NO_PROXY=localhost,127.0.0.1
DOCKER_RUN_OPTS += --network host -e https_proxy -e HTTPS_PROXY -e no_proxy=localhost,127.0.0.1 \
  -e CURL_CA_BUNDLE=/etc/ssl/extra-ca.pem -v $(CA_FILE):/etc/ssl/extra-ca.pem:ro
endif

.PHONY: help
help: ## show this list
	@awk 'BEGIN {FS = ":.*## "} /^[a-zA-Z0-9_.-]+:.*## / {printf "  \033[36m%-14s\033[0m %s\n", $$1, $$2}' $(MAKEFILE_LIST)

.PHONY: setup
setup: ## create .venv with cwltool and dev tools
	python3 -m venv .venv
	.venv/bin/pip install -q -r requirements-dev.txt
	@echo "activate with: source .venv/bin/activate"

.PHONY: image
image: ## build the tools image from source (htslib/samtools/bcftools + their test suites)
	docker build $(DOCKER_BUILD_OPTS) --build-arg RUN_TESTS=1 -t $(TOOLS_IMAGE) docker/tools
	docker pull $(HAPPY_IMAGE)

.PHONY: data
data: ## download the HG002 region, GIAB truth sets and stratifications into data/ (DATASET_ENV, DATA_DIR for another sample)
	docker run --rm $(DOCKER_RUN_OPTS) -u $$(id -u):$$(id -g) -v "$$PWD":/work -w /work \
	  -e DATASET_ENV=$(DATASET_ENV) -e DATA_DIR=$(DATA_DIR) $(TOOLS_IMAGE) scripts/prepare_data.sh
	(cd $(DATA_DIR) && sha256sum -c --quiet MANIFEST.sha256) && echo "data verified"

.PHONY: run
run: ## run the CWL workflow -> $(OUT)/HG002.report.html
	scripts/run_pipeline.sh -o $(OUT) threads=$(THREADS)
	python3 scripts/qc_gate.py $(OUT)/HG002.report.json

.PHONY: repro
repro: ## run twice (4 and 2 threads) and compare VCF/BAM/hap.py byte for byte
	scripts/check_reproducibility.sh

.PHONY: callers
callers: ## Strelka2 and DeepVariant on the BAM of $(OUT), compared with bcftools -> results/callers/compare.md
	for c in strelka2 deepvariant; do
	  scripts/run_pipeline.sh -w cwl/workflows/call-$$c.cwl -o results/callers/$$c \
	    bam=$(OUT)/HG002.bam reference=data/ref/ref.fa threads=$(THREADS)
	done
	python3 scripts/compare_callers.py bcftools=$(OUT) strelka2=results/callers/strelka2 \
	  deepvariant=results/callers/deepvariant --base strelka2 \
	  --json results/callers/compare.json --md results/callers/compare.md
	@echo "comparison: results/callers/compare.md"

.PHONY: metric
metric: ## genotype-concordance metric of patent RU 2846268 next to GA4GH -> results/metrics/patent_metric.md
	mkdir -p results/metrics
	python3 scripts/concordance.py --truth-dir data/truth --ref data/ref/ref.fa --strata data/strat \
	  --compare results/callers/compare.json \
	  --json results/metrics/patent_metric.json --md results/metrics/patent_metric.md \
	  bcftools=$(OUT)/HG002.vcf.gz strelka2=results/callers/strelka2/HG002.strelka2.vcf.gz \
	  deepvariant=results/callers/deepvariant/HG002.deepvariant.vcf.gz
	@echo "metric: results/metrics/patent_metric.md"

.PHONY: rnaseq-image
rnaseq-image: ## build the RNA-seq image: STAR 2.7.11b, featureCounts built from source + its tests
	scripts/fetch_source.sh $(SUBREAD_SHA256) docker/rnaseq/vendor/subread-2.1.1-source.tar.gz \
	  https://downloads.sourceforge.net/$(SUBREAD_PATH) https://master.dl.sourceforge.net/$(SUBREAD_PATH)
	docker build $(DOCKER_BUILD_OPTS) --build-arg RUN_TESTS=1 -t $(RNASEQ_IMAGE) docker/rnaseq

.PHONY: rnaseq-data
rnaseq-data: ## download UHR/HBR RNA-seq with ERCC spike-ins, chr22 + ERCC92 reference, GENCODE, ERCC truth
	docker run --rm $(DOCKER_RUN_OPTS) -u $$(id -u):$$(id -g) -v "$$PWD":/work -w /work \
	  $(TOOLS_IMAGE) scripts/prepare_rnaseq_data.sh
	(cd data/rnaseq && sha256sum -c --quiet MANIFEST.sha256) && echo "rnaseq data verified"

.PHONY: rnaseq
rnaseq: ## RNA-seq workflow (STAR + featureCounts) checked against ERCC -> $(RNASEQ_OUT)/rnaseq.report.md
	scripts/run_pipeline.sh -w cwl/workflows/rnaseq.cwl -j cwl/jobs/rnaseq-uhr-hbr.yml -o $(RNASEQ_OUT) threads=$(THREADS)
	python3 scripts/qc_gate.py $(RNASEQ_OUT)/rnaseq.report.json

.PHONY: fastp-isize-image
fastp-isize-image: ## fastp 1.4.0 from source: as released and with the insert-size patch (D-23)
	docker build $(DOCKER_BUILD_OPTS) -t $(FASTP_ISIZE_IMAGE) docker/fastp-isize

.PHONY: fastp-isize
fastp-isize: ## release vs patched fastp on 1-4 threads -> results/fastp_isize_threads.md
	scripts/check_fastp_isize.sh results/fastp_isize_threads.md

.PHONY: depth
depth: ## accuracy vs depth: thin reads to 5-35x, three callers at each depth (~30 min, 4 threads) -> docs/results/depth
	scripts/depth_series.sh results/depth
	python3 scripts/depth_curve.py results/depth --json docs/results/depth/curve.json --md docs/results/depth/curve.md
	python3 scripts/render_depth_figure.py

.PHONY: cram
cram: ## BAM vs CRAM 3.0, 3.1 and 3.1 archive: size, time, same records and calls -> docs/results/cram
	scripts/check_cram.sh results/cram $(OUT)/HG002.bam data/ref/ref.fa
	python3 scripts/cram_report.py results/cram --json docs/results/cram/cram.json --md docs/results/cram/cram.md

.PHONY: aggregation
aggregation: ## frequency database: variant representation across callers and AN from gVCF (after make depth)
	scripts/compare_representation.sh results/representation \
	  bcftools=results/depth/f1.0_s1/run/HG002.vcf.gz \
	  strelka2=results/depth/f1.0_s1/strelka2/HG002.strelka2.vcf.gz \
	  deepvariant=results/depth/f1.0_s1/deepvariant/HG002.deepvariant.vcf.gz
	mkdir -p docs/results/aggregation
	cp results/representation/representation.json results/representation/representation.md docs/results/aggregation/
	python3 scripts/callable_sites.py results/depth \
	  --json docs/results/aggregation/callable.json --md docs/results/aggregation/callable.md

TRIO_OUT ?= results/trio
TRIO_INPUTS = --ref data/ref/ref.fa \
  --vcf HG002_giab=data/truth/giab_v4.2.1.vcf.gz --vcf HG003_giab=data/hg003/truth/giab_v4.2.1.vcf.gz \
  --vcf HG004_giab=data/hg004/truth/giab_v4.2.1.vcf.gz \
  --bed data/truth/giab_v4.2.1.bed --bed data/hg003/truth/giab_v4.2.1.bed --bed data/hg004/truth/giab_v4.2.1.bed

.PHONY: trio
trio: ## trio HG002/HG003/HG004: Mendelian errors and KING kinship; a swapped file must be caught (after make data run) -> $(TRIO_OUT)
	for s in hg003 hg004; do
	  [ -s data/$$s/MANIFEST.sha256 ] || $(MAKE) data DATASET_ENV=config/dataset-$$s.env DATA_DIR=data/$$s
	  [ -s results/$$s/$${s^^}.vcf.gz ] || scripts/run_pipeline.sh -j cwl/jobs/$$s-chr20.yml -o results/$$s threads=$(THREADS)
	done
	# in the tools image: samtools counts the reads at every Mendelian error
	docker run --rm $(DOCKER_RUN_OPTS) -u $$(id -u):$$(id -g) -v "$$PWD":/work -w /work $(TOOLS_IMAGE) \
	  python3 scripts/trio_check.py $(TRIO_INPUTS) \
	  --vcf HG002=$(OUT)/HG002.vcf.gz --vcf HG003=results/hg003/HG003.vcf.gz --vcf HG004=results/hg004/HG004.vcf.gz \
	  --bam HG002=$(OUT)/HG002.bam --bam HG003=results/hg003/HG003.bam --bam HG004=results/hg004/HG004.bam \
	  --trio HG002,HG003,HG004 --trio HG002_giab,HG003_giab,HG004_giab \
	  --truth HG002=HG002_giab --truth HG003=HG003_giab --truth HG004=HG004_giab \
	  --expect HG002,HG002_giab=duplicate --expect HG003,HG003_giab=duplicate --expect HG004,HG004_giab=duplicate \
	  --expect HG002,HG003=parent-offspring --expect HG002,HG004=parent-offspring --expect HG003,HG004=distant \
	  --md $(TRIO_OUT)/trio.md --json $(TRIO_OUT)/trio.json
	# negative control: the mother's calls under the father's label must fail the check
	if python3 scripts/trio_check.py $(TRIO_INPUTS) \
	  --vcf HG002=$(OUT)/HG002.vcf.gz --vcf HG003=results/hg004/HG004.vcf.gz --vcf HG004=results/hg004/HG004.vcf.gz \
	  --expect HG003,HG003_giab=duplicate --expect HG003,HG004=distant \
	  --md $(TRIO_OUT)/swap.md --json $(TRIO_OUT)/swap.json > /dev/null; then
	  echo "trio: a swapped file was not caught" >&2; exit 1
	fi
	echo "trio: the swapped file is caught, see $(TRIO_OUT)/swap.md"

MIX_FRACTIONS ?= 0.01 0.02 0.05
CONTAM_OUT ?= results/contamination

.PHONY: contamination
contamination: ## HG003 reads mixed with HG004 at 1, 2, 5 %: the added share must be recovered (after make trio) -> $(CONTAM_OUT)
	args=()
	for f in $(MIX_FRACTIONS); do
	  d=data/mix/HG003_HG004_$$f
	  [ -s $$d/mix.json ] || python3 scripts/mix_reads.py --prefix HG003 --fraction $$f --out $$d \
	    --main data/hg003/reads/HG003_R1.fastq.gz data/hg003/reads/HG003_R2.fastq.gz \
	    --other data/hg004/reads/HG004_R1.fastq.gz data/hg004/reads/HG004_R2.fastq.gz
	  [ -s results/mix/$$f/HG003.vcf.gz ] || scripts/run_pipeline.sh -j cwl/jobs/hg003-chr20.yml -o results/mix/$$f \
	    threads=$(THREADS) reads_1=$$d/HG003_R1.fastq.gz reads_2=$$d/HG003_R2.fastq.gz
	  added=$$(python3 -c 'import json, sys; print(json.load(open(sys.argv[1]))["fraction"])' $$d/mix.json)
	  args+=(--sample "HG003+HG004_$$f=results/mix/$$f/HG003.vcf.gz,results/mix/$$f/HG003.bam")
	  args+=(--expect "HG003+HG004_$$f=HG004:$$added:HG003" --report "HG003+HG004_$$f=results/mix/$$f/HG003.report.json")
	done
	mkdir -p $(CONTAM_OUT)
	for f in $(MIX_FRACTIONS); do cp data/mix/HG003_HG004_$$f/mix.json $(CONTAM_OUT)/mix_$$f.json; done
	# in the tools image: samtools counts the reads
	docker run --rm $(DOCKER_RUN_OPTS) -u $$(id -u):$$(id -g) -v "$$PWD":/work -w /work $(TOOLS_IMAGE) \
	  python3 scripts/contamination.py --ref data/ref/ref.fa \
	  --bed data/truth/giab_v4.2.1.bed --bed data/hg003/truth/giab_v4.2.1.bed --bed data/hg004/truth/giab_v4.2.1.bed \
	  --candidate HG002=$(OUT)/HG002.vcf.gz --candidate HG003=results/hg003/HG003.vcf.gz \
	  --candidate HG004=results/hg004/HG004.vcf.gz \
	  --sample HG002=$(OUT)/HG002.vcf.gz,$(OUT)/HG002.bam --sample HG003=results/hg003/HG003.vcf.gz,results/hg003/HG003.bam \
	  --sample HG004=results/hg004/HG004.vcf.gz,results/hg004/HG004.bam --report HG003=results/hg003/HG003.report.json \
	  "$${args[@]}" --md $(CONTAM_OUT)/contamination.md --json $(CONTAM_OUT)/contamination.json

GLNEXUS_IMAGE ?= ghcr.io/dnanexus-rnd/glnexus@sha256:3882cbfba342b1a8cd22955c941fb174480ca468df2027ca267114db3ac1d06d
JOINT_OUT ?= results/joint

.PHONY: joint
joint: ## trio: DeepVariant gVCF per sample, joint genotyping with GLnexus; accuracy and Mendelian errors, single vs joint (after make trio) -> $(JOINT_OUT)
	mkdir -p $(JOINT_OUT)
	declare -A bam=([HG002]=$(OUT)/HG002.bam [HG003]=results/hg003/HG003.bam [HG004]=results/hg004/HG004.bam)
	declare -A dat=([HG002]=data [HG003]=data/hg003 [HG004]=data/hg004)
	gvcfs=() happy=()
	for s in HG002 HG003 HG004; do
	  l=$${s,,}; d=$${dat[$$s]}
	  [ -s results/dv/$$l/$$s.deepvariant.g.vcf.gz ] || scripts/run_pipeline.sh -w cwl/workflows/call-deepvariant.cwl \
	    -j cwl/jobs/$$l-chr20.yml -o results/dv/$$l bam=$${bam[$$s]} reference=$$d/ref/ref.fa threads=$(THREADS)
	  gvcfs+=(results/dv/$$l/$$s.deepvariant.g.vcf.gz)
	done
	docker run --rm $(DOCKER_RUN_OPTS) -u $$(id -u):$$(id -g) -v "$$PWD":/work -w /work $(GLNEXUS_IMAGE) \
	  glnexus_cli --config DeepVariantWGS --threads $(THREADS) --dir /tmp/glnexus.db "$${gvcfs[@]}" > $(JOINT_OUT)/trio.bcf
	docker run --rm $(DOCKER_RUN_OPTS) -u $$(id -u):$$(id -g) -v "$$PWD":/work -w /work $(TOOLS_IMAGE) bash -c '
	  set -euo pipefail
	  bcftools view --no-version -Oz -o $(JOINT_OUT)/trio.vcf.gz $(JOINT_OUT)/trio.bcf && tabix -f -p vcf $(JOINT_OUT)/trio.vcf.gz
	  for s in HG002 HG003 HG004; do
	    bcftools view --no-version -s $$s -Oz -o $(JOINT_OUT)/$$s.joint.vcf.gz $(JOINT_OUT)/trio.vcf.gz
	    tabix -f -p vcf $(JOINT_OUT)/$$s.joint.vcf.gz
	  done'
	for s in HG002 HG003 HG004; do
	  l=$${s,,}; d=$${dat[$$s]}
	  [ -s $(JOINT_OUT)/happy_$$l/giab_v4.2.1.summary.csv ] || scripts/run_pipeline.sh -w cwl/tools/happy.cwl \
	    -j cwl/jobs/$$l-chr20.yml -o $(JOINT_OUT)/happy_$$l truth_name=giab_v4.2.1 \
	    truth_vcf=$$d/truth/giab_v4.2.1.vcf.gz truth_bed=$$d/truth/giab_v4.2.1.bed \
	    query_vcf=$(JOINT_OUT)/$$s.joint.vcf.gz reference=$$d/ref/ref.fa stratification=$$d/strat threads=$(THREADS)
	  happy+=(--happy "$$s=results/dv/$$l/giab_v4.2.1.summary.csv,$(JOINT_OUT)/happy_$$l/giab_v4.2.1.summary.csv")
	done
	python3 scripts/trio_check.py $(TRIO_INPUTS) \
	  --vcf HG002=$(JOINT_OUT)/HG002.joint.vcf.gz --vcf HG003=$(JOINT_OUT)/HG003.joint.vcf.gz \
	  --vcf HG004=$(JOINT_OUT)/HG004.joint.vcf.gz --vcf HG002_dv=results/dv/hg002/HG002.deepvariant.vcf.gz \
	  --vcf HG003_dv=results/dv/hg003/HG003.deepvariant.vcf.gz --vcf HG004_dv=results/dv/hg004/HG004.deepvariant.vcf.gz \
	  --trio HG002,HG003,HG004 --trio HG002_dv,HG003_dv,HG004_dv \
	  --truth HG002=HG002_giab --truth HG003=HG003_giab --truth HG004=HG004_giab \
	  --truth HG002_dv=HG002_giab --truth HG003_dv=HG003_giab --truth HG004_dv=HG004_giab \
	  --md $(JOINT_OUT)/trio.md --json $(JOINT_OUT)/trio.json > /dev/null
	python3 scripts/joint_compare.py --trio $(JOINT_OUT)/trio.json "$${happy[@]}" \
	  --md $(JOINT_OUT)/joint.md --json $(JOINT_OUT)/joint.json

.PHONY: db
db: ## load result directories into results/results.sqlite and print the summary
	python3 scripts/results_db.py ingest $$(ls -d results/*/ | grep -v '\.work/$$')
	python3 scripts/results_db.py summary

.PHONY: test
test: ## unit tests with coverage; fails on skipped tests
	python3 -m pytest --junitxml=var/junit.xml --cov=bin --cov=scripts --cov-report=term-missing
	python3 scripts/check_no_skips.py var/junit.xml

.PHONY: lint
lint: ## CWL validation, ruff, shellcheck, claims linter
	for f in cwl/tools/*.cwl cwl/workflows/*.cwl; do cwltool --validate "$$f" >/dev/null; done && echo "CWL: all valid"
	ruff check bin scripts tests
	ruff format --check bin scripts tests
	shellcheck -x scripts/*.sh slurm/*.sh slurm/*.sbatch
	python3 scripts/lint_claims.py
	python3 scripts/check_links.py

.PHONY: evidence
evidence: ## rebuild evidence.json from tests and the reference run
	python3 scripts/build_evidence.py

.PHONY: figures
figures: ## rebuild evidence.json and the SVG figures in docs/assets (they show the test count, hence the order)
	python3 scripts/build_evidence.py --no-tests
	python3 scripts/render_infographic.py
	python3 scripts/render_rnaseq_figure.py
	python3 scripts/render_depth_figure.py
	python3 scripts/build_evidence.py

.PHONY: site
site: ## build the Pages site into public/ and check it in a browser (8 devices x 2 themes, WCAG 2.2 AA)
	python3 scripts/build_site.py --out public
	(cd scripts && npm ci --no-audit --no-fund)  # subshell: with .ONESHELL a bare cd would move the next line too
	node scripts/check_site.js public

.PHONY: slurm
slurm: ## submit the one-node Slurm job (cwltool + Apptainer)
	mkdir -p logs && sbatch slurm/run_cwltool_apptainer.sbatch

.PHONY: clean
clean: ## remove run outputs (keeps data/ and the images)
	rm -rf results var logs public .pytest_cache .ruff_cache .coverage
