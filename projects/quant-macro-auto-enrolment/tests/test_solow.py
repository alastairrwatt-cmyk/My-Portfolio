"""Tests File Complete"""
import numpy as np

from solow import simulate, steady_state, golden_rule_saving

def test_path_converges_to_steady_state():
    path = simulate(k0=0.25, T=200)
    assert abs(path[-1] - steady_state()) < 1e-6

def test_golden_rule_matches_closed_form():

    test_alpha_2 = 0.25
    test_alpha_3 = 0.75

    s_grid = np.linspace(0.01, 0.99, 99)

    s_gold = golden_rule_saving(s_grid)
    assert abs(s_gold - 0.33) <= 0.01

    s_gold_2 = golden_rule_saving(s_grid, alpha=test_alpha_2)
    assert abs(s_gold_2 - test_alpha_2) <= 0.01

    s_gold_3 = golden_rule_saving(s_grid, alpha=test_alpha_3)
    assert abs(s_gold_3 - test_alpha_3) <= 0.01



