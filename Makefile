PANDOC ?= pandoc
NOTES = nuclear-mechanics staggered-hadron-coverage wilson-determinant-box glue-trace-matching pion-trace-moments ward-spectral-weight openai-wilson-interface spectral-matching gauge-extensions wilson-charged-sectors
PDFS = $(NOTES:%=papers/%.pdf)
TEACHING = papers/gauge-to-hadrons/teaching
COLOUR_BOX = papers/fixed-box-continuum
CHAINS = lattice/staggered-hadrons
CHAIN_NOTES = $(CHAINS)/tangent-crossing.pdf $(COLOUR_BOX)/massive-determinant.pdf $(COLOUR_BOX)/complementary-minors.pdf $(CHAINS)/folded-baryon.pdf $(COLOUR_BOX)/baryon-resolution.pdf $(COLOUR_BOX)/charge-supercurrent.pdf
CHAIN_NOTES += $(COLOUR_BOX)/charge-descent.pdf
FLAVOUR_NOTES = papers/charged-supercurrents/paper.pdf models/su3_nf3_4d_chiral/anomalous-residues.pdf models/su3_nf3_4d_chiral/axial-volumes.pdf models/su3_nf3_4d_chiral/positive-volumes.pdf
FLAVOUR_NOTES += papers/charged-supercurrents/neutron-current.pdf
DENSITY_NOTES = $(addprefix $(COLOUR_BOX)/,single-slice-density.pdf density-response.pdf local-density.pdf bulk-density.pdf)
EQUIVALENCE = papers/pion-algebra/paper.pdf papers/schwinger-pions/paper.pdf papers/two-pion-energy/paper.pdf models/su2_nf2_4d_wilson/fiveplet.pdf
UV_NOTES = papers/pion-uv/paper.pdf papers/pion-loops/paper.pdf papers/four-dimensions/paper.pdf lattice/pion-spin/gap.pdf papers/pion-range/paper.pdf papers/ym-gap/paper.pdf papers/longitudinal-pion/paper.pdf papers/energy-density-gap/paper.pdf lattice/pion-spin/paper.pdf
.PHONY: papers
papers: $(UV_NOTES)
papers: papers/energy-density-gap/spin-window.pdf
papers: papers/energy-density-gap/pion-band.pdf
papers: papers/energy-density-gap/neutral-force.pdf
papers: lattice/pion-spin/bubble/local-four.pdf lattice/pion-spin/bubble/mode-response.pdf
papers: lattice/pion-spin/bubble/axial.pdf
papers: lattice/pion-spin/bubble/seam.pdf
papers: lattice/pion-spin/bubble/bands/extension/extension.pdf
papers: lattice/pion-spin/bubble/bands/bands.pdf
papers: models/su3_nf3_4d_chiral/dashen_regulator.pdf
papers: models/su3_nf3_4d_chiral/dashen_family.pdf
papers: models/su3_nf3_4d_chiral/dashen_single.pdf
papers: $(EQUIVALENCE) $(PDFS) $(DENSITY_NOTES) $(CHAIN_NOTES) $(FLAVOUR_NOTES) lattice/staggered-hadrons/light-chain.pdf lattice/staggered-hadrons/susy-crossing.pdf papers/hadron-coverage/paper.pdf papers/one-link-meson-band/paper.pdf papers/reverse-link-meson/paper.pdf papers/heavy-meson-spectral-measure/paper.pdf papers/heavy-meson-band-count/paper.pdf papers/fixed-box-continuum/paper.pdf papers/gauge-to-hadrons/paper.pdf $(TEACHING)/paper-a4.pdf papers/field-matching-counterexample/paper.pdf
papers/one-link-meson-band/paper.pdf: papers/one-link-meson-band/paper.md
	cd papers/one-link-meson-band && $(PANDOC) --from=markdown+tex_math_single_backslash --pdf-engine=xelatex -V geometry:margin=1in -V colorlinks=true -o paper.pdf paper.md
papers/reverse-link-meson/paper.pdf: papers/reverse-link-meson/paper.md
	cd papers/reverse-link-meson && $(PANDOC) --from=markdown+tex_math_single_backslash --pdf-engine=xelatex -V geometry:margin=1in -V colorlinks=true -o paper.pdf paper.md
papers/heavy-meson-spectral-measure/paper.pdf: papers/heavy-meson-spectral-measure/paper.md
	cd papers/heavy-meson-spectral-measure && $(PANDOC) --from=markdown+tex_math_single_backslash --pdf-engine=xelatex -V geometry:margin=1in -V colorlinks=true -o paper.pdf paper.md
papers/heavy-meson-band-count/paper.pdf: papers/heavy-meson-band-count/paper.md
	cd papers/heavy-meson-band-count && $(PANDOC) --from=markdown+tex_math_single_backslash --pdf-engine=xelatex -V geometry:margin=1in -V colorlinks=true -o paper.pdf paper.md
papers/fixed-box-continuum/paper.pdf: papers/fixed-box-continuum/paper.md
	cd papers/fixed-box-continuum && $(PANDOC) --from=markdown+tex_math_single_backslash --pdf-engine=xelatex -V geometry:margin=1in -V colorlinks=true -o paper.pdf paper.md
papers/field-matching-counterexample/paper.pdf: papers/field-matching-counterexample/paper.tex
	@build_dir=$$(mktemp -d) && trap 'rm -rf -- "$$build_dir"' EXIT && \
	cd papers/field-matching-counterexample && \
	for pass in 1 2; do xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory="$$build_dir" paper.tex || exit 1; done && \
	cp "$$build_dir/paper.pdf" paper.pdf
$(TEACHING)/paper-a4.pdf: $(TEACHING)/paper-a4.tex $(wildcard $(TEACHING)/figures/*.pdf)
	@build_dir=$$(mktemp -d) && trap 'rm -rf -- "$$build_dir"' EXIT && \
	cd "$(TEACHING)" && \
	for pass in 1 2; do xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory="$$build_dir" paper-a4.tex || exit 1; done && \
	cp "$$build_dir/paper-a4.pdf" paper-a4.pdf
papers/gauge-to-hadrons/paper.pdf: papers/gauge-to-hadrons/paper.md papers/gauge-to-hadrons/electron-threshold.png
	cd papers/gauge-to-hadrons && $(PANDOC) --from=markdown+tex_math_single_backslash --pdf-engine=xelatex -V geometry:margin=1in -V colorlinks=true -o paper.pdf paper.md
papers/gauge-to-hadrons/electron-threshold.png: papers/gauge-to-hadrons/vacuum_polarization.py
	python3 papers/gauge-to-hadrons/vacuum_polarization.py
papers/hadron-coverage/paper.pdf: papers/hadron-coverage/paper.md papers/hadron-coverage/sector-ordering.png
	cd papers/hadron-coverage && $(PANDOC) --from=markdown+tex_math_single_backslash --pdf-engine=xelatex -V geometry:margin=1in -V colorlinks=true -o paper.pdf paper.md
papers/hadron-coverage/sector-ordering.png: papers/hadron-coverage/figure.py lattice/staggered-hadrons/results/crossings-10.json
	python3 papers/hadron-coverage/figure.py
papers/%.pdf: %.md
	@mkdir -p papers
	$(PANDOC) --from=markdown+tex_math_single_backslash --pdf-engine=xelatex -V geometry:margin=1in -V colorlinks=true -o "$@" "$<"
lattice/staggered-hadrons/susy-crossing.pdf: lattice/staggered-hadrons/susy-crossing.md
	cd lattice/staggered-hadrons && $(PANDOC) --from=markdown+tex_math_single_backslash --pdf-engine=xelatex -V papersize=a4 -V geometry:margin=22mm -V colorlinks=true -o susy-crossing.pdf susy-crossing.md
$(UV_NOTES) $(EQUIVALENCE) $(DENSITY_NOTES) $(CHAIN_NOTES) $(FLAVOUR_NOTES): %.pdf: %.md
	cd $(@D) && $(PANDOC) --from=markdown+tex_math_single_backslash --pdf-engine=xelatex -V papersize=a4 -V geometry:margin=22mm -V colorlinks=true -o $(@F) $(<F)
papers/pion-uv/paper.pdf: papers/pion-uv/shear.png
papers/pion-uv/shear.png: papers/pion-uv/figure.py papers/pion-uv/shear.py
	python3 $<
papers/pion-range/paper.pdf: papers/pion-range/mass.png
papers/pion-range/mass.png: papers/pion-range/figure.py papers/pion-range/mass.py papers/pion-range/mass-samples.npz
	python3 $<
models/su3_nf3_4d_chiral/dashen_single.pdf: models/su3_nf3_4d_chiral/dashen_single.tex
	@build_dir=$$(mktemp -d) && trap 'rm -rf -- "$$build_dir"' EXIT && \
	cd models/su3_nf3_4d_chiral && \
	for pass in 1 2; do xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory="$$build_dir" dashen_single.tex || exit 1; done && \
	cp "$$build_dir/dashen_single.pdf" dashen_single.pdf
models/su3_nf3_4d_chiral/dashen_family.pdf: models/su3_nf3_4d_chiral/dashen_family.tex
	@build_dir=$$(mktemp -d) && trap 'rm -rf -- "$$build_dir"' EXIT && \
	cd models/su3_nf3_4d_chiral && \
	for pass in 1 2; do xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory="$$build_dir" dashen_family.tex || exit 1; done && \
	cp "$$build_dir/dashen_family.pdf" dashen_family.pdf
models/su3_nf3_4d_chiral/dashen_regulator.pdf: models/su3_nf3_4d_chiral/dashen_regulator.tex
	@build_dir=$$(mktemp -d) && trap 'rm -rf -- "$$build_dir"' EXIT && \
	cd models/su3_nf3_4d_chiral && \
	for pass in 1 2; do xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory="$$build_dir" dashen_regulator.tex || exit 1; done && \
	cp "$$build_dir/dashen_regulator.pdf" dashen_regulator.pdf
papers/energy-density-gap/neutral-force.pdf: papers/energy-density-gap/neutral-force.tex
	@build_dir=$$(mktemp -d) && trap 'rm -rf -- "$$build_dir"' EXIT && \
	cd papers/energy-density-gap && \
	for pass in 1 2; do xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory="$$build_dir" neutral-force.tex || exit 1; done && \
	cp "$$build_dir/neutral-force.pdf" neutral-force.pdf
papers/energy-density-gap/pion-band.pdf: papers/energy-density-gap/pion-band.tex
	@build_dir=$$(mktemp -d) && trap 'rm -rf -- "$$build_dir"' EXIT && \
	cd papers/energy-density-gap && \
	for pass in 1 2; do xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory="$$build_dir" pion-band.tex || exit 1; done && \
	cp "$$build_dir/pion-band.pdf" pion-band.pdf
papers/energy-density-gap/spin-window.pdf: papers/energy-density-gap/spin-window.tex
	@build_dir=$$(mktemp -d) && trap 'rm -rf -- "$$build_dir"' EXIT && \
	cd papers/energy-density-gap && \
	for pass in 1 2; do xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory="$$build_dir" spin-window.tex || exit 1; done && \
	cp "$$build_dir/spin-window.pdf" spin-window.pdf
papers/energy-density-gap/paper.pdf: papers/energy-density-gap/support.png
papers/energy-density-gap/support.png: papers/energy-density-gap/geometry.py
	python3 $<
lattice/pion-spin/bubble/bands/bands.pdf: lattice/pion-spin/bubble/bands/bands.tex
	@build_dir=$$(mktemp -d) && trap 'rm -rf -- "$$build_dir"' EXIT && \
	cd lattice/pion-spin/bubble/bands && \
	for pass in 1 2; do xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory="$$build_dir" bands.tex || exit 1; done && \
	cp "$$build_dir/bands.pdf" bands.pdf
lattice/pion-spin/bubble/bands/extension/extension.pdf: lattice/pion-spin/bubble/bands/extension/extension.tex
	@build_dir=$$(mktemp -d) && trap 'rm -rf -- "$$build_dir"' EXIT && \
	cd lattice/pion-spin/bubble/bands/extension && \
	for pass in 1 2; do xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory="$$build_dir" extension.tex || exit 1; done && \
	cp "$$build_dir/extension.pdf" extension.pdf
lattice/pion-spin/bubble/local-four.pdf: lattice/pion-spin/bubble/local-four.tex
	@build_dir=$$(mktemp -d) && trap 'rm -rf -- "$$build_dir"' EXIT && \
	cd lattice/pion-spin/bubble && \
	for pass in 1 2; do xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory="$$build_dir" local-four.tex || exit 1; done && \
	cp "$$build_dir/local-four.pdf" local-four.pdf
lattice/pion-spin/bubble/axial.pdf: lattice/pion-spin/bubble/axial.tex
	@build_dir=$$(mktemp -d) && trap 'rm -rf -- "$$build_dir"' EXIT && \
	cd lattice/pion-spin/bubble && \
	for pass in 1 2; do xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory="$$build_dir" axial.tex || exit 1; done && \
	cp "$$build_dir/axial.pdf" axial.pdf
lattice/pion-spin/bubble/seam.pdf: lattice/pion-spin/bubble/seam.tex
	@build_dir=$$(mktemp -d) && trap 'rm -rf -- "$$build_dir"' EXIT && \
	cd lattice/pion-spin/bubble && \
	for pass in 1 2; do xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory="$$build_dir" seam.tex || exit 1; done && \
	cp "$$build_dir/seam.pdf" seam.pdf
lattice/pion-spin/bubble/mode-response.pdf: lattice/pion-spin/bubble/mode-response.tex
	@build_dir=$$(mktemp -d) && trap 'rm -rf -- "$$build_dir"' EXIT && \
	cd lattice/pion-spin/bubble && \
	for pass in 1 2; do xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory="$$build_dir" mode-response.tex || exit 1; done && \
	cp "$$build_dir/mode-response.pdf" mode-response.pdf
lattice/pion-spin/paper.pdf: lattice/pion-spin/flow.png lattice/pion-spin/volumes.png
lattice/pion-spin/flow.png: lattice/pion-spin/flow.py lattice/pion-spin/spin-results.json lattice/pion-spin/prediction.json
	python3 $< --figure "$@"
lattice/pion-spin/volumes.png: lattice/pion-spin/volume_plot.py lattice/pion-spin/volume-results.json lattice/pion-spin/spin-results.json
	python3 $< --figure "$@"
papers/four-dimensions/paper.pdf: papers/four-dimensions/dimension.png
papers/four-dimensions/dimension.png: papers/four-dimensions/figure.py papers/four-dimensions/spacing.py papers/four-dimensions/binding.py
	python3 $<
papers/schwinger-pions/paper.pdf: papers/schwinger-pions/thresholds.png
papers/schwinger-pions/thresholds.png: papers/schwinger-pions/plot.py
	python3 $<
papers/two-pion-energy/paper.pdf: papers/two-pion-energy/crossing-and-binding.png
papers/two-pion-energy/crossing-and-binding.png: papers/two-pion-energy/plot.py papers/two-pion-energy/relative.py
	python3 $<
lattice/staggered-hadrons/light-chain.pdf: lattice/staggered-hadrons/light-chain.md lattice/staggered-hadrons/light-comparison.png
	cd $(@D) && $(PANDOC) --from=markdown+tex_math_single_backslash --pdf-engine=xelatex -V papersize=a4 -V geometry:margin=22mm -V colorlinks=true -o $(@F) $(<F)
lattice/staggered-hadrons/light-comparison.png: lattice/staggered-hadrons/light_comparison.py lattice/staggered-hadrons/results/light-chain.json lattice/staggered-hadrons/results/light-profiles.json
	python3 $<
$(COLOUR_BOX)/baryon-resolution.pdf: $(COLOUR_BOX)/baryon-filter.png
$(COLOUR_BOX)/baryon-filter.png: $(COLOUR_BOX)/baryon_filter.py
	python3 $<
$(COLOUR_BOX)/local-density.pdf: $(COLOUR_BOX)/local-density.png
$(COLOUR_BOX)/local-density.png: $(COLOUR_BOX)/local_density_plot.py $(COLOUR_BOX)/local_density_exact.py
	python3 $(COLOUR_BOX)/local_density_plot.py
