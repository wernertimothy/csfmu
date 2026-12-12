"""Tests of the tire model.

Settings for the model-independent tests in tests/integration/:

FEEDTHROUGH_IN_PART_OF_THE_RANGE: the forces F_x, F_y depend directly on the
hub velocities v_x, v_y only below v_low (the low-speed damping), and on the
load F_z only while the tire slips. At the start values (free rolling at
25 m/s, the contact patch not deflected) neither acts, so the checks that a
declared dependency is visible there are skipped. test_tire.py checks each
dependency where it acts.
"""

FEEDTHROUGH_IN_PART_OF_THE_RANGE = True
