PANDOC ?= pandoc
NOTES = staggered-hadron-coverage wilson-determinant-box glue-trace-matching ward-spectral-weight openai-wilson-interface spectral-matching gauge-extensions wilson-charged-sectors
PDFS = $(NOTES:%=papers/%.pdf)
.PHONY: papers
papers: $(PDFS) papers/hadron-coverage/paper.pdf
papers/hadron-coverage/paper.pdf: papers/hadron-coverage/paper.md papers/hadron-coverage/sector-ordering.png
	cd papers/hadron-coverage && $(PANDOC) --from=markdown+tex_math_single_backslash --pdf-engine=xelatex -V geometry:margin=1in -V colorlinks=true -o paper.pdf paper.md
papers/hadron-coverage/sector-ordering.png: papers/hadron-coverage/figure.py lattice/staggered-hadrons/results/crossings-10.json
	python3 papers/hadron-coverage/figure.py
papers/%.pdf: %.md
	@mkdir -p papers
	$(PANDOC) --from=markdown+tex_math_single_backslash --pdf-engine=xelatex -V geometry:margin=1in -V colorlinks=true -o "$@" "$<"
