"""
rescoring
=========

Additive, research-grade rescoring and consensus layer.

This package never replaces the primary AutoDock Vina ranking. It attaches
additional scoring columns (from independent scoring functions) to the docked
poses, optionally filters physically invalid poses (PoseBusters), and produces a
consensus ranking. Every component fails soft: a missing external binary or an
unavailable optional dependency degrades to "skip and record", never an
exception that could abort a screening run.

Convention: all rescorers return a score where LOWER IS BETTER (kcal/mol-like),
so consensus aggregation is consistent across scoring functions.
"""
