#!/usr/bin/env python3
"""Step 2: inherit step 1 annotation source (default pass_threshold); rebuild LD scores and S-LDSC fits."""
from batch_nominal_all_enrichment import common, run_step


if __name__=='__main__':
    try:
        raise SystemExit(run_step(2,['ldscores','sldsc'],__doc__))
    except (OSError,ValueError,KeyError) as exc:
        common.log(f'ERROR: {exc}')
        raise SystemExit(1)
