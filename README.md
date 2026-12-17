# Fastest Python 3.13 Maze Shortest-Path Solver

[![make.fun](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![Rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/TonyWanders/maze-shortest-path-20261217/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![Reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/TonyWanders/maze-shortest-path-20261217/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

Entry for the make.fun bounty [Fastest Python 3.13 Maze Shortest-Path Solver](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447).

`main.py` reads the mazes in `/input/<id>.in` (one or more grids of `#`,
`.`, `S`, `E`, separated by one empty line) and writes one answer per
maze to `/output/<id>.out`: the number of moves in a shortest
4-directional path from `S` to `E`, or `-1` when no path exists.

It is built for speed. Trivial cases (adjacent `S`/`E`, no walls, a
walled-in end, a clear straight line) are answered directly. A
monotone-path check (row bitmask DP over the `S`-`E` rectangle) settles
open grids, pillar lattices and most low-wall random mazes at the
Manhattan distance. Mostly-open mazes otherwise use bidirectional
breadth-first search over Python integers used as bit sets, one bit per
maze byte, with a level cap that falls back to a cell-by-cell search for
long-corridor and perfect mazes, where bit sets are slow; most other
mazes use bidirectional BFS expanding the smaller frontier, and very
open ones plain level-by-level BFS over a padded bytearray grid. The
choice is made per maze from its wall share and the Manhattan distance
between `S` and `E`. Standard library only, deterministic.

## License

MIT. See [LICENSE](LICENSE).
