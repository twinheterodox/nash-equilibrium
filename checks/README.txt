Bounds on Nash equilibria in five-player binary games
Computational certificate, version 1, 2 December 2026

Run the following commands from the checks/ directory with Python 3.10
or later. All inputs are included and all five programs use the standard
library. The counts below are ordered by number of mixing players, from
zero through five.

191 certified equilibria (Theorem 1, lower bound)

  python3 -B verify_boxes.py payoffs-191.json boxes-191.json
  python3 -B verify_boxes_taylor.py payoffs-191.json boxes-191.json

Both programs verify the same 191 disjoint boxes by independent exact
rational calculations. The counts are 16, 0, 40, 40, 52, 43. Each box
contains exactly one regular equilibrium, with a strict best response for
every fixed player. The certificate leaves open whether this payoff table
has additional equilibria outside the boxes.

Row i of payoffs-191.json gives the advantage of action 1 over action 0
at the sixteen pure opponent profiles in lexicographic order. Opponents
are ordered by increasing player number, with the last bit varying
fastest. In boxes-191.json a five-character state fixes each pure player
at 0 or 1. An asterisk marks a mixing player. Divide the listed center
coordinates by 2^96 in increasing mixing-player order. The radius in
each mixing coordinate is 2^(-48).

Three-cube orientations (Theorem 1, upper bound)

  python3 -B verify_cube_patterns.py

The enumeration of all 4,096 orientations finds eight equality patterns.
It also checks that a nonconstant coloring of the four-cube has at least
six squares containing both colors. Section 3.3 gives the proof and the
incidence argument that rules out 143 equilibria with at most three mixers.

Two comparison games (Sections 2.1 and 5)

  python3 -B verify_two_rows.py payoffs-189.json payoffs-boundary.json

In each game three payoff rows factor. Fixing the zero factor in each
such mixing row leaves at most two equations, which the program solves
by exact linear or quadratic elimination.

  Input                   Counts by mixers          Boundary  Interior  Total
  payoffs-189.json        16, 0, 40, 41, 48, 44         145        44    189
  payoffs-boundary.json   16, 0, 40, 41, 57, 27         154        27    181

Three saturated facets (Theorem 3 at five players)

  python3 -B verify_three_facets.py

The program substitutes 71 rational profiles in payoffs-three-facets.json.
It verifies 44 fully mixed equilibria and nine in the relative interior
of each of the facets x0=0, x0=1, and x4=0.
