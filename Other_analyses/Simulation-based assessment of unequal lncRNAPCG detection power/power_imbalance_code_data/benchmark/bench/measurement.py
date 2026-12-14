"""Observation error is added only after the structural equations have been solved."""
import numpy as np
import pandas as pd

def observe(latent,kinds,reliabilities,seed):
    latent=np.asarray(latent,float)
    kinds=np.asarray(kinds)
    r=np.array([float(reliabilities[k]) for k in kinds])
    if np.any(~np.isfinite(r)) or np.any((r<=0)|(r>1)):
        raise ValueError('Measurement reliability must be in (0,1]')
    rng=np.random.default_rng(np.random.SeedSequence([int(seed),8675309]))
    # Common random errors across the paired conditions; the generating SEM RNG
    # is never consumed here. Changing reliability cannot change latent biology.
    z=rng.normal(size=latent.shape)
    signal_var=latent.var(axis=1,ddof=1)
    expected_error_var=signal_var*(1-r)/r
    error=z*np.sqrt(expected_error_var)[:,None]
    observed=latent+error
    actual_error_var=error.var(axis=1,ddof=1)
    audit=pd.DataFrame(dict(kind=kinds,target_reliability=r,
        latent_variance=signal_var,expected_error_variance=expected_error_var,
        realized_error_variance=actual_error_var,
        realized_variance_component_reliability=signal_var/(signal_var+actual_error_var),
        observed_variance=observed.var(axis=1,ddof=1),
        latent_error_covariance=np.mean((latent-latent.mean(axis=1)[:,None])*
            (error-error.mean(axis=1)[:,None]),axis=1)*latent.shape[1]/(latent.shape[1]-1)))
    return observed,audit
