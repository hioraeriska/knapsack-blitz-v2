# 0/1 Knapsack Blitz — Exact Solver v2

[![make.fun competition](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/hioraeriska/knapsack-blitz-v2/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/hioraeriska/knapsack-blitz-v2/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver in Python 3.13, standard library only. It
reads the batch from `/input/<id>.in` and writes one optimal value per
case to `/output/<id>.out`.

Per case it dispatches by shape: an all-fit fast exit, reduced-cost
core fixing around the LP break item with branch-and-bound on the
remaining core, a SWAR packed-field DP over capacities, a SWAR
packed-field DP over values (remaining-capacity lanes), weight
grouping for tiny capacities with many items, or a Pareto
meet-in-the-middle for large weights and values. Every path is exact;
approximate answers are never returned.
