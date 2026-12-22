# The stationary Collatz quotient has a nonnegative recompression receipt

The [Principia frontier](https://github.com/PrincipiaMathOrg/collatz/blob/510467f1350a1c5076a11d21118dc9fefcee12b7/agent-code/collatz-frontier/README.md) distinguishes inverse-fiber extension from descent covers. The following concerns only the stationary synchronous quotient and extends the [corrected mantissa law](https://github.com/eliottcassidy2000/math/blob/a92b26e073301e9095b98eee6feb92cd3b6aa8ab/research/riemann-principia-collatz-stationary-quotient-irrational-mantissa.md).

On a nonperiodic component let n_j be the least representative of phase j, and write P(x)=x L(x) for the convergent multiplicative correction from that note. Put a_j=v₂(3n_j+1), x_j=U(n_j), y_j=n_(j+1). Since x_j and y_j merge synchronously, P(x_j)/P(y_j)=2^(b_j) for an integer b_j. More precisely for any equal-depth merger witness, b_j is the total halving budget from x_j minus the total from y_j. This follows by iterating P(Ux)=3P(x)/2^a and cancelling the shared endpoint. The integer is independent of witness.

As j→+∞ both corrections L(x_j) and L(y_j) tend uniformly to one by the reciprocal-tail proof: their later quotient representatives are n_(j+1+t). Since x_j≥y_j and L(x_j)≥1, for all sufficiently large j the ratio P(x_j)/P(y_j)>1/2. Thus b_j≥0. Exactly
```
P(n_(j+1)) = 3 P(n_j) / 2^(a_j+b_j)
sum_{i=j}^{j+k-1} b_i =
  k log₂ 3 − sum_{i=j}^{j+k-1} a_i + log₂(P(n_j)/P(n_(j+k))).
```
Replacing P by n in the second formula produces an error tending to zero uniformly over k≥1, since the correction is an endpoint difference. In particular, once the error is less than 1/2 the integer total recompression is recovered by rounding the uncorrected expression. Eventually n_(j+1)>n_j **iff** a_j=1 and b_j=0: the corrected ratio is either 3/2 or at most 3/4, and corrections tend uniformly to one. A zero recompression mark does not assert the representatives literally coincide after one step.

## Three archive transfers to test

1. [Fixed-H SCC rationality versus modular form](https://github.com/eliottcassidy2000/math/blob/d6c3e077145f8f31cc540d59bd4bda6d1fb54dd1/05-knowledge/results/session27_repunits_lattices_20261022/session27-modular/report.md): an exact generating function need not live in the proposed modular category. Here the phase has an exact rotation law but forgets all integer recompression marks. The natural first inventory is a marked series carrying both halving and recompression counts, rather than a modularity inference from phase.
2. [Capacity transport of the decorated score demand](https://github.com/eliottcassidy2000/math/blob/d6c3e077145f8f31cc540d59bd4bda6d1fb54dd1/05-knowledge/results/capacity_flow_metagraph_transport_20261021/session23b-capacity/PROOF.md): the demand is shifted, not preserved by itself. The exact Collatz analog is the integer correction a_j→a_j+b_j after projection, instead of transporting the original one-step valuation unchanged.
3. [The cube's outer shear on the two marked tetrahedral sheets](https://github.com/eliottcassidy2000/math/blob/d6c3e077145f8f31cc540d59bd4bda6d1fb54dd1/research/littlewood-octahedral-slab-reflected-tetrahedra-cube-tower.md): the abstract group type misses the distinguished geometric action. Here b_j=0 records equal merger budgets, not equality of the marked inputs.

A fourth comparison is [Euler's unequal raw phase banks](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2174a12c12b4ed077a729fdd5da6eb847db040d1/research/euler-project03-full-wild-fiber-arbitrary-raw-phase-bank.md): 57 unbalanced reads lose more precision than 40 balanced reads. Analogous **test**, not an equivalence: stratify the finite least-endpoint tables by b and ask whether rare positive receipts concentrate in specific ternary shores rather than averaging them away. The identity alone neither supplies such a concentration bound nor excludes a divergent component.
