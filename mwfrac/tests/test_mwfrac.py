import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import fracture as fr
import run_fracture as rf


def _modulus(monkey_iso=None):
    _, (nodes, tris, region, iface) = rf.rve(h=0.8e-6)
    cell = fr.Cell(nodes, tris, region, iface, False, 25.0, interface=fr.Interface(strength=1e12))
    return cell.run([0.001], rf.SIDE, rf.SIDE)[0]["stress"] / 0.001


def test_uniform_cell_returns_resin_modulus(monkeypatch):
    monkeypatch.setattr(fr, "fibre_stiffness", lambda axis: fr.iso_stiffness(3e9, 0.35))
    assert abs(_modulus() / 3e9 - 1) < 0.02


def test_cross_section_modulus_in_expected_range():
    assert 5.5e9 < _modulus() < 8.0e9


def test_thermal_strain_zero_at_stress_free_temperature():
    assert abs(fr.Resin().thermal_strain(fr.T_STRESS_FREE)) < 1e-12


def test_interface_weakens_only_when_it_follows_the_resin():
    r = fr.Resin()
    assert fr.Interface(follows_resin=True).at(100, r)[0] < fr.Interface(follows_resin=True).at(25, r)[0]
    assert fr.Interface(follows_resin=False).at(100, r)[0] == fr.Interface(follows_resin=False).at(25, r)[0]
