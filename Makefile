PAPER ?=
RUN = uv run --frozen python -B scripts/run.py
SCOPE = $(if $(PAPER),--paper $(PAPER),)
.PHONY: setup build verify audit finite integrity report check registry impact
setup:
	uv sync --frozen
build audit finite integrity report check:
	$(RUN) $@ $(SCOPE)
verify:
	$(RUN) verify $(SCOPE)
	$(RUN) finite $(SCOPE)
registry:
	uv run --frozen python scripts/registry.py --write
impact:
	uv run --frozen python scripts/registry.py --impact $(ID)
