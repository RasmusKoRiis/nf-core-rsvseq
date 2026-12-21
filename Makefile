SHELL := /bin/bash
.SHELLFLAGS := -eo pipefail -c
PYTHON ?= python3
PRETTIER ?= npx --yes prettier@3.6.2
export NXF_SYNTAX_PARSER := v1
export NXF_ANSI_LOG := false

.PHONY: check lint smoke nf-test test
check: lint test smoke nf-test

lint:
	git ls-files -z -- 'bin/*.py' 'scripts/*.py' 'tests/*.py' | xargs -0 -n 1 $(PYTHON) -m black --required-version 25.1.0 --line-length 120 --check
	git ls-files -z | xargs -0 $(PRETTIER) --check --ignore-unknown
	git ls-files -z -- '*.sh' | xargs -0 -n 1 bash -n

test:
	$(PYTHON) -m pytest -q tests/test_report_schema.py

smoke:
	nextflow config . -profile test,docker -flat > /dev/null
	nextflow run . --help
	$(PYTHON) tests/report_schema/check.py

nf-test:
	nf-test test tests/default.nf.test
