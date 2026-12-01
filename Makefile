PANDOC ?= pandoc
NOTES = staggered-hadron-coverage wilson-determinant-box glue-trace-matching ward-spectral-weight openai-wilson-interface spectral-matching gauge-extensions wilson-charged-sectors
PDFS = $(NOTES:%=papers/%.pdf)
.PHONY: papers
papers: $(PDFS)
papers/%.pdf: %.md
	@mkdir -p papers
	$(PANDOC) --from=markdown+tex_math_single_backslash --pdf-engine=xelatex -V geometry:margin=1in -V colorlinks=true -o "$@" "$<"
