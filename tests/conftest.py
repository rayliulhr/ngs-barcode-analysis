import pytest

from bcscreen.simulate import SimConfig, simulate_screen


@pytest.fixture(scope="session")
def small_sim(tmp_path_factory):
    d = tmp_path_factory.mktemp("sim")
    cfg = SimConfig(n_variants=150, n_control_variants=20, molecules_pre=25_000, molecules_post=25_000,
                    frac_enriched=0.08, frac_depleted=0.08, seed=11)
    sim = simulate_screen(d, cfg)
    sim["dir"] = d
    return sim
