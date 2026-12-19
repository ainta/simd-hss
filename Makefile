PYTHON ?= python3
MATCHED := artifact/matched
.PHONY: verify matched-check simd-check matched-build matched-notes

verify:
	$(PYTHON) -B $(MATCHED)/boolean/report.py --data-only
	$(PYTHON) -B $(MATCHED)/report.py
	$(PYTHON) -B $(MATCHED)/boolean/test_report.py
	$(PYTHON) -B $(MATCHED)/test_evidence.py

matched-check simd-check: verify

matched-build:
	bash $(MATCHED)/build.sh

matched-notes:
	mkdir -p build/matched/notes
	cd $(MATCHED) && set -e; for name in asymptotics measurements; do \
		for pass in 1 2; do \
			pdflatex -halt-on-error -interaction=nonstopmode -file-line-error \
				-output-directory=../../build/matched/notes "$$name.tex"; \
		done; \
	done
