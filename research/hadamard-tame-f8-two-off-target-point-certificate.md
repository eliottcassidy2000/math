# Two off-target points witness the tame F8 packing obstruction

Let K=F2[t]/(t³+t+1), use simultaneous squaring on K², and put Q={0,1}². Choose P=(1+t,1+t²) and R=(1+t,1+t+t²).

For every F2-valued invariant function h whose reduced polynomial has total degree at most seven, the XOR of its four readings on Q equals h(P) XOR h(R).

To prove this, squaring rotates each positive exponent by multiplication by 2 modulo 7, using representatives 1 through 7; 0 stays 0. Invariance identifies the reduced coefficients along these orbits. The F2-valued condition then makes those coefficients binary, since it identifies each one with its own square. There are 24 orbits in total and exactly 11 survive the degree-seven bound. Here are the readings on their orbit sums, computed with t³=t+1:

| Representative | P | R | Q XOR |
|---|---:|---:|---:|
| (0,0) | 1 | 1 | 0 |
| (0,1) | 1 | 1 | 0 |
| (0,3) | 0 | 0 | 0 |
| (0,7) | 1 | 1 | 0 |
| (1,0) | 1 | 1 | 0 |
| (1,2) | 0 | 1 | 1 |
| (1,4) | 1 | 0 | 1 |
| (1,6) | 0 | 1 | 1 |
| (3,0) | 0 | 0 | 0 |
| (3,4) | 1 | 0 | 1 |
| (7,0) | 1 | 1 | 0 |

For a retraction to Q each named fiber indicator has XOR 1 on Q, so each degree-seven fiber must contain exactly one of the *same two off-target points*. Disjointness allows at most two cheap fibers. This gives the exact degree-eight lower bound for any three named fibers and for the full register. Separate coordinate traces attain degree eight.

With weights 0<u<=v, each of the 13 excluded orbits contains a term (a,b) with a+b>=8 and b>=4, as checked by the same exponent rotation on the 8×8 grid. Its weighted degree is at least 4u+4v. Below that bound only the displayed orbit sums can survive. Separate traces attain 4u+4v. Thus the linear witness also proves the exact weighted result for *any three* named fibers.

The general device is to match the XOR on the target with a smaller off-target set as linear functionals on the permitted invariant space. Each cheap fiber needs at least one point of that witness set. This replaces a search over partitions by a linear certificate.

Earlier finite results: [Gauss](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0c0e0eaf69336a925af6b8d95ade70c01fbb4e81/research/gauss-project11-tame-f8-two-binary-lanes-exact.md), [Euclid](https://github.com/eliottcassidy2000/absolute-shtuka/blob/39220fa93e2c0e3672d1df472672bafb577595ad/research/euclid-project11-tame-f8-weighted-two-lane-rigidity.md), [Hardy](https://github.com/eliottcassidy2000/abstract-structures/blob/2295cc91317ca22526c3c66f060147fe324c6e62/abstract-concepts/witt-tame-f8-named-fiber-staircase.md). This concerns finite point maps, not integral descent.
