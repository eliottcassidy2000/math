# Protected Hall matching gives 1,781 depth-six ties

Conditional on a degree-57 Moore graph, the farther endpoint admits a positive rank certificate with 1781 ties at depth six. Combine [Erdos's averaged fifth moment](https://github.com/eliottcassidy2000/math/blob/29e46292d0e432950b85c2b71fbc105fd8e7d1fc/research/erdos-moore-fifth-moment-1789-depth-six-ties.md) with the [large-bank reparenting](https://github.com/eliottcassidy2000/math/blob/161dac531e7a3e64542daa842bbde96c69856e1e/research/gauss-moore-39-shore-hall-moment-1826-ties.md). The improvement is that no untouched center is needed: reserve pairs of children instead.

## Forty shores and 772 pins

Take 40 of the 57 leaf shores. Each has 56 leaves and any two have a perfect matching. The induced bank is 39-regular. After subtracting the shore-constant K40 modes its first five moments (degrees 0 through 4) are (2200,0,85800,-59280,4413240). The full leaf graph has spectrum 56 once, -1 56 times, +7 1672 times and -8 1463 times. For completeness: the constant radial three-dimensional quotient has spectrum 57,7,-8; the two nonconstant shore-level copies (center and leaf constants) have a 2x2 block with off-diagonal sqrt(56) and diagonal 0,-1, hence eigenvalues 7,-8 each 56 times. The remaining multiplicities follow by subtracting from the Moore spectrum, and K57 gives the full leaf shore-constant spectrum independently. Thus the full leaf fifth trace is 530893440. Closed walks of length five are pentagons, and any repeated shore on a pentagon would put the two occurrences at cyclic distance at most two, violating the matching property. For a uniformly chosen 40-shore set the expected fifth contrast moment is therefore 530893440*(40)_5/(57)_5 -39^5+39.

Use the nonnegative trace test (x+8)(53x^2+76x-585)^2 for the contrast spectrum (x>=-8 by ambient interlacing). The ratio of its expected trace to one +7 contribution is exactly 122759/159<773. Choose a bank with at most 772 pins, defined as pivot coordinates of the projector kernel supported on the bank. A pin itself has zero flow for every allowed flow vector, but it can inherit the nonzero singleton flow of its assigned outside child.

## Force a protected pair at each potentially bad center

For a center of a selected shore to give a zero cut after reparenting, it is necessary that it receive exactly one moved leaf from each of the 17 outside shores. In fact if a cut indicator plus removed-label coefficients lies in ker(P), then (7I-A) applied to it is constant. Its root row is -1, and its row at each outside center is minus the number of moved children from that shore into the cut. All would have to equal -1. Thus only a selected center with exactly 17 pins can cause trouble. For each such center preassign two of its pins to children in the *same* outside shore.

Use six particular outside shores for these preassignments. There are at most 40 problematic centers, so at most 80 preassigned children. At every stage one of the six shores has at most 15 occupied labels. The 17 pins in the selected shore match injectively into that outside shore, giving at least two free choices. Choose those two matches. By construction this center can never receive exactly one child from every exterior shore.

## Finish all other matches

Say p<=80 children were preassigned. Each remaining pin has at least 11 free neighbors, since only six outside shores have used labels, and one neighbor lies in each. Any two pins have codegree at most one, so for a subset of s<=111 remaining pins, Cauchy-Schwarz on degrees yields Hall (11^2-11+1=111).

For larger s use the 17-shore spectral Hall estimate before removing preassigned labels:
    |N(X)| >= g(s) = 289*s / (225/4 + ((17-(225/4)/40)/56)*s).
This is obtained from the +/-7.5 centered adjacency norm and shore-constant/contrast split exactly as in the 39-shore certificate. The function g(s)-s is concave. On 111<=s<=772-p the endpoint checks are g(111)>368>111+80 and g(772-p)>=g(692)>772. Hence g(s)>=s+p throughout. Removing the p used labels still leaves Hall, so the partial matching extends.

Reparent all children. Every selected center cut now survives by the protected-pair test; an outside center cut has no moved children from other shores, so its root row -1 and the zero row at another outside center differ. The outside singleton and pin-child cuts and rank test are unchanged from the weighted tree proof. The common-displacement ties at denominator 64 force the rank ceiling, with at most 3249-2240+772=1781 ties. The 1730 target and Moore graph existence remain open.
