.DEFAULT_GOAL := reproduce
PYTHON_VERSION ?= 3.13
PY := uv run --locked --extra dev --python $(PYTHON_VERSION) python

.PHONY: setup data tables analysis tail test clean reproduce

setup:
	uv sync --locked --extra dev --python $(PYTHON_VERSION)

data:
	$(PY) scripts/01_fetch_raw.py

tables: data
	$(PY) scripts/02_extract_tables.py

analysis: tables
	$(PY) scripts/03_analyze_colony_yield.py

tail: analysis
	$(PY) scripts/04_analyze_tail_length.py

test: data
	$(PY) -m pytest -q

reproduce: tail test

clean:
	rm -rf data/derived/* figures/* results/*
	@touch data/derived/.gitkeep
