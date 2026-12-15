#!/usr/bin/env python3
"""Step 3: inherit step 1 annotation source (default pass_threshold); fit fgwas single/joint."""
from batch_nominal_all_enrichment import common, run_step


if __name__=='__main__':
    try:
        raise SystemExit(run_step(3,['fgwas'],__doc__))
    except (OSError,ValueError,KeyError) as exc:
        common.log(f'ERROR: {exc}')
        raise SystemExit(1)
