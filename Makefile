# One-command reproduction of everything that runs from committed files (no cGENIE output or Java needed).
#   make all     run R and Python tests, then regenerate statistics and figures
#   make golden  regenerate the R reference values the Python port is tested against
.PHONY: all test test-r test-py stats golden
all: test stats

test: test-r test-py
test-r:
	Rscript -e 'testthat::test_dir("tests/testthat", stop_on_failure = TRUE)'
test-py:
	python3 -m pytest -q python/tests

stats:
	Rscript "R scripts/pipeline/08_readme_summary.R"
	Rscript "R scripts/pipeline/09_extra_plots.R"
	Rscript "R scripts/pipeline/10_sensitivity.R"

golden:
	Rscript tests/fixtures/make_golden.R
