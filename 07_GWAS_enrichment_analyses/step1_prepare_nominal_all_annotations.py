#!/usr/bin/env python3
"""Step 1: audit commands/Table S2; prepare shared nominal.pass_threshold annotations."""
from batch_nominal_all_enrichment import common, run_step


if __name__=='__main__':
    try:
        raise SystemExit(run_step(1,['audit','prepare'],__doc__))
    except (OSError,ValueError,KeyError) as exc:
        common.log(f'ERROR: {exc}')
        raise SystemExit(1)
