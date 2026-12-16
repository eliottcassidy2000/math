# An exact hierarchy for geometric amplitudes in the four-phase wheel

Use [Gauss's common-start circle theorem](https://github.com/eliottcassidy2000/math/blob/6e264a5a403605a1ed18aea0723d7162b973da7b/research/gilbreath-four-phase-common-start-amplitude-circle-exponent.md). For the amplitude set A_r={1,q,…,q^(r−1)} with **even integer q≥4**, its invariant is
  δ(A_r) = (1−q^(1−r))/(2(q−1)).
This solves the continuous placement problem without enumerating breakpoints. For q=4 there is no small-prime obstruction, and for each fixed r the least joint wheel-admissible center satisfies
  log g_min(n;A_r) = [3/(7+2·4^(1−r)) + o(1)] n.
The exact exponents for 1,2,3,4 simultaneous rails are 1/3, 2/5, 8/19, 32/75; they increase to 3/7 as r grows **after** the fixed-r asymptotics. Every pair separately costs at most 2/5. No uniform error estimate as r varies with n is asserted.

## The minimizing arc cannot switch signs

Write h_j=1/2+q^ju mod1, j=0,…,r−1. These circle points obey h_(j+1)=q h_j+1/2 mod1, since q is even. Let C=1/(2(q−1)). The upper bound is attained by the explicit real representatives
  x_j=C(1−q^(j+1−r)),    0≤j<r,
which obey x_(j+1)=q x_j−1/2 and finish at 0. Choose u=x₀−1/2. All marks lie in [0,C(1−q^(1−r))].

For the lower bound we may restrict attention to an enclosing arc of length ℓ≤C containing 0. Lift it to [−a,b] with a,b≥0 and a+b=ℓ, and choose representatives x_j there. The absolute value of x_(j+1)−q x_j is at most qℓ≤q/[2(q−1)]<3/2. Each difference is a half-integer, so it is +1/2 or −1/2. If both signs occur, the + step forces some input at most (b−1/2)/q and the − step forces some input at least (1/2−a)/q. Their separation is ≥(1−ℓ)/q, forcing ℓ≥1/(q+1). But 1/(q+1)>C for q≥4. Therefore all steps use the same sign. Reflect the arc if necessary so they all use −1/2.

Put y=x_(r−1). Solving backward gives x₀=C(1−q^(1−r))+q^(1−r)y. If y≥0, the arc containing 0 and x₀ already has the claimed length or more. If y≤0, the separation x₀−y is at least the claimed length. This proves the bound, including r=1. For r>1 equality forces y=0, so the minimizing configuration is unique up to reflection on the circle.

## Local arithmetic and scope

If q is an even perfect square coprime to 15, all amplitudes meet the standing hypotheses. For any odd p not dividing q, their nonzero classes are in the subgroup of squares and hence cannot fill F_p^×. If p divides q, the only classes among the amplitudes are 1 and 0. Thus {0}∪2A_r never fills F_p (finite obstruction from the cited theorem), and the same circle formula produces the exponent 1/(3−4δ) for every such base. In particular the q=4 obstruction is not a collision at a small prime. It is the cost of making **all** the phases fit the same arc; separate pair-compatible starts do not suffice. This is analogous to retaining a single cut in the [Gilbreath shared-seam observer](https://github.com/eliottcassidy2000/math/blob/8395ad60a26bb9334780ab34bed2c2cc186df593/research/gilbreath-sharp-six-gap-word-common-seven-through-ten-seam-rates.md), not an equivalence to that repair model. The result concerns common wheel starts, not simultaneous runs of consecutive primes.
