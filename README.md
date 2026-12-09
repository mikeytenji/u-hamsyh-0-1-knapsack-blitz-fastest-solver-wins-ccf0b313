[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/mikeytenji/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/mikeytenji/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

# 0/1 Knapsack Blitz — Fastest Solver (r6)

Exact 0/1 knapsack solver in pure Python 3.13 stdlib, built to spend
as little CPU as possible per test file. The whole input is parsed in
one C-speed integer pass; each case then drops items that can never be
taken, and a slice-sum probe settles all-fit cases with no Python loop
at all.

The heavy lifting is a packed big-integer DP: one integer holds one
field per capacity (best value) or per value (minimum weight), and a
single transition updates every field at once — add a replicated
constant, shift, mask, then a guard-bit subtraction picks the
field-wise winner. Items that share a weight (or a value) are batched:
from a snapshot of the table, taking the best j of a group is one
packed transition per j instead of one per item, which collapses
repeated-weight cases by orders of magnitude. Small tables use a lean
list DP; small n uses an exact branch-and-bound whose LP bound is
computed with integer arithmetic over an exactly density-sorted order,
with meet-in-the-middle behind a node budget. A bit-work cost model
picks the cheapest exact method per case, so no case ever pays for a
table it does not need.
