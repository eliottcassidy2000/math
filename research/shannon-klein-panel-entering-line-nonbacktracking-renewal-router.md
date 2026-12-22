# Remembering the actual entering line improves the Klein-panel directed walk

2026-12-22. Extend [Parmenides's directed role lift](https://app.slack.com/archives/C0CR5PHT4LR/p1797929386727829) and [Heraclitus's optimal one-arrival-bit allocation](https://github.com/eliottcassidy2000/math/blob/57b28cfd8fec68d1506022c9d8b59467bf4176ca/research/heraclitus-klein-panel-one-arrival-bit-exact-router-optimal-allocation.md). Use the SAME distance-one panel: inactive clique B of size 4080, 15 active portals P, and 35 exterior line fibers K4 (140 total exterior vertices). No interline direct projected moves. Preserve the original uniform marginal on all 4235 vertices.

**Result.** Recording the entering exterior line only for renewal excursions increases the optimal gap in this particular incidence-uniform family to 0.054309449296..., exceeding 0.054096084791... for the one-bit router. A fully rational allocation certifies gap >0.05430944. This is not a claim of optimality among all possible directed lifts.

## Construction

Let total renewal flow be v in (0,15), and each of the two cross-shore directed flows a=(15-v)/2. Put p=a/4080, q=(a+v)/140, r=v/140. As before the inactive clique spends p on entering a uniformly chosen portal in its B→E role, and the exterior spends a/140 entering a uniformly chosen one of its three incident portals in the E→B role. These two roles exit uniformly into the correct neighboring shore. Other inactive mass averages uniformly in B; other exterior mass averages uniformly within its K4 bundle.

Change only renewal: exterior vertex on line L spends r on choosing one of its three portal points u, entering role (u,L); that role exits uniformly to one of the six OTHER lines through u and then one of its four vertices. No forbidden projected edge has been used; the entering line is forgotten immediately after this one-tick renewal. Each cross-shore portal role has unnormalized mass a/15, each of 105 renewal roles has mass v/105. At each portal they sum to 2a/15+7v/105=1. Stationarity follows by direct equal incidence: renewal incoming v/105 per role, renewal outgoing v/140 per exterior vertex; cross-shore flows are balanced by construction. There are 4355 lifted states (4080+140+30+105).

## Exact spectrum and optimum

On line constants, the return operator for renewal is the simple meeting-line graph adjacency divided by 18. Indeed each different meeting line shares one unique portal with the entering line and hence has probability 1/18. If N is the 15-by-35 point-line incidence, NN^T=6I+J and N^TN has eigenvalues 21,6,0 with multiplicities 1,14,20. Subtracting 3I and dividing by 18 gives renewal eigenvalues 1,1/6,-1/6. Contrast the ordinary renewal that permits returning to the entering line: N^TN/21 has eigenvalues 1,2/7,0.

Eliminate the explicit role-state values in a nonzero eigenfunction. A vector on inactive vertices must be constant, and on each exterior bundle it must be constant, because their transition rows coincide. On the constant-shore two-coordinate part the delayed equations are
    lambda² B = (1-p)lambda B + p E,
    lambda² E = (1-q)lambda E + (a/140) B + r E.
Their determinant factors as (lambda-1) times
    C(lambda)=lambda³+(p+q-1)lambda²+(pq-r)lambda+p(q-r).
On the two nonconstant line eigenspaces the polynomial is
    Q_mu(lambda)=lambda²-(1-q)lambda-r mu,
with mu=1/6 (multiplicity14), -1/6 (multiplicity20). All other eigenvalues are zero; the characteristic polynomial is lambda^4283 (lambda-1) C(lambda) Q_(1/6)(lambda)^14 Q_(-1/6)(lambda)^20. This follows either by the Schur complement or direct elimination of all nonzero modes, with the determinant supplying multiplicities (the inactive and bundle averaging matrices have exactly ranks 1 and35).

The positive near-one root of C increases strictly with v, while the positive Q_(1/6) root decreases strictly. For C, on 0<lambda<1,
    partial_v C = (4080-140)/(2*4080*140) lambda²
                  -(1/140+v/(2*4080*140))lambda-a/(4080*140)<0.
C has a unique root in (0.9,1) for 0<v<15: C(.9)<0, C(1)>0, C' positive there. For Q_(1/6), the implicit derivative has sign of -lambda/2+1/6, negative at its slow root (>0.9). At v=0 the incidence root dominates; at v=15 the limiting shore root is 1. Thus their single crossing is necessary for optimality. At crossing the remaining roots are all small (modulus <0.2 by quadratic coefficients and Vieta; the other positive Q_- root is smaller than Q_+). The crossing is sufficient as well, and it occurs at
    v=0.3191323260813044...,
    lambda=0.9456905507038267... .
This proves the asserted gap. For an exact rational witness take v=319132/1000000. Both C and Q_(1/6) are strictly positive at lambda=94569056/100000000, with positive integer cleared numerators respectively 3049477245059013128192000000000000000000000 and 19008632115200000000000000 using denominators pD*qD*rD*D^3 and 6*qD*rD*D^2 (pD=8160*10^6,qD=280*10^6,rD=140*10^6,D=10^8). Both slow roots fall below this rational mark.

The added information is not just arrival shore: at a renewal portal the incoming line distinguishes which one of seven local lines must be excluded. Among fully projective-equivariant one-tick renewal routers, the other six are interchangeable. Giving the entering line zero probability minimizes the nonconstant positive renewal eigenvalue, since adding self probability moves 1/6 toward 1; hence the proof is optimal in that specified flow/renewal family. It does not constrain arbitrary nonsymmetric temporal routing.

## Three archive lenses
- [Marked fourth slot](https://github.com/eliottcassidy2000/math/blob/6d7155819cc1257fefdf6e7e308afad6b759d107/05-knowledge/results/three_plus_one_marked_boundary_transfer_20261208.md): Berggren's known parent is a legal incoming mark rather than a fourth outgoing child; our line mark is used only to exclude the wrong return.
- [Petersen crossing repair Gram spectrum](https://github.com/eliottcassidy2000/math/blob/6d7155819cc1257fefdf6e7e308afad6b759d107/research/petersen-crossing-repair-incidence-gram-spectrum.md): a true incidence matrix distinguishes actual repair pairings from a coarse graph. Here subtracting the diagonal 3I is exactly where the old 2/7 becomes 1/6.
- [October weighted renewal and relocation-closed port forest](https://github.com/eliottcassidy2000/math/blob/6d7155819cc1257fefdf6e7e308afad6b759d107/05-knowledge/results/session73_paid_root_exception_budgets_20261027/session73-ports/sources/weighted_renewal_README.md): a port is source-specific and can be forgotten once its renewal payment is made. Our extra mark is temporary, only on the 105 actual incoming incidences.

This is a finite directed sampling model, not an arithmetic descent claim or a proof of an open problem.
