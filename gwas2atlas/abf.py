import numpy as np


def abf_pips(beta, se, prior_sd=0.2):
    """Single-causal-variant posteriors from Wakefield approximate Bayes factors; needs no LD."""
    beta, se = np.asarray(beta, float), np.asarray(se, float)
    r = prior_sd**2 / (prior_sd**2 + se**2)
    log_bf = 0.5 * (np.log1p(-r) + r * (beta / se) ** 2)
    w = np.exp(log_bf - log_bf.max())
    return w / w.sum()


def credible_set(pips, coverage=0.95):
    order = np.argsort(-pips)
    n = int(np.searchsorted(np.cumsum(pips[order]), coverage) + 1)
    member = np.zeros(len(pips), bool)
    member[order[:n]] = True
    return member
