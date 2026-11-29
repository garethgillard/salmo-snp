from .annotate import annotate, connect, rsid
from .benchmark import benchmark
from .formats import RESERVED, InputError, TooMany, detect, q
from .score import WEIGHTS, RulesError, check_weights, load_weights, rules_file, scored
from .sv import annotate_svs

__all__ = ["annotate", "annotate_svs", "benchmark", "check_weights", "connect", "detect", "InputError", "load_weights",
           "package_version", "q", "RESERVED", "rsid", "rules_file", "RulesError", "scored", "TooMany", "WEIGHTS"]


def package_version():
    """snpscore's version: its own distribution's, or salmo-snp's when snpscore came with the whole app installed from
    the repository's root (pip install git+https://github.com/garethgillard/salmo-snp: one distribution, salmo-snp,
    holding snpscore; the two versions are kept the same, snpportal/tests/test_tools.py), else 'unknown' (a source
    tree). Pools, jobs and releases record it, so it must not depend on how snpscore was installed."""
    from importlib.metadata import PackageNotFoundError, version
    for name in ("snpscore", "salmo-snp"):
        try:
            return version(name)
        except PackageNotFoundError:
            pass
    return "unknown"
