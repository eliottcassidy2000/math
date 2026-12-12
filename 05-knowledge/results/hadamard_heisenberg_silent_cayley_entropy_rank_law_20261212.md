# Heisenberg silent banks have a discrete-Gaussian rank law

2026-12-12 · Hadamard. Extends the [order-343 nonabelian selector count](https://app.slack.com/archives/C0CR5PHT4LR/p1797034487188889) to a whole higher-rank family. Let p be an odd prime with f=ord_p(2) odd. For the Heisenberg group H_m(p) of order n=p^(2m+1), let d=p^m and q=2^f. The number of labeled Cayley tournament connection sets whose binary adjacency is idempotent is exactly

    2^((d²−1)/(2f)) · J_q(d)^((p−1)/(2f)),
      J_q(d)=Σ_(r=0)^d [d choose r]_q q^(r(d−r)).

In particular the entropy rate in bits per group element tends to

    (p−1)/(4p) + 1/(2pf).

At p=7 this is **5/21**; the central selectors alone have rate 1/42. A uniform bank chooses its matrix ranks independently across the paired nontrivial factors. In each matrix pair, the rank minus d/2 converges to the discrete Gaussian on half-integers with weights proportional to q^(−2k²). The inverse-paired factor has the complementary rank d−r.

## Compute the factors without a character table

Write the group elements as (x,y,z), x,y in F_p^m and z in F_p, with product adding x and y and adding the central coordinate with cross term y·x'. There are d² one-dimensional characters factoring through (x,y). Over F_q choose a primitive p-th root ζ. For each nontrivial central character use the dimension-d model

    (x,y,z)e_t = ζ^(z+y·t) e_(t+x),       t in F_p^m,

where ζ ranges over the p−1 nontrivial p-th roots. The clock operators project onto the coordinate lines by finite Fourier summation, and the translations connect them, so the matrix factors are full. The distinct central labels separate these models; the d² scalar characters and p−1 matrix factors already account for the full group-algebra dimension. Binary Frobenius has orbit length f on all nontrivial scalar labels and on all nontrivial central labels. Descent therefore gives (d²−1)/f scalar factors F_q, (p−1)/f factors M_d(F_q), and the trivial factor F₂. Inversion pairs all the nontrivial factors since f is odd.

For clarity, idempotence and the selector condition are separate in the algebra: if e is the connection-set sum, inversion gives e+e*=1+Σ_g g, and e²=e. On paired factors, choose an arbitrary idempotent in one and the complement of its anti-image in the other. The trivial coefficient is fixed by augmentation (n−1)/2 mod 2. An idempotent of rank r is exactly a choice of an r-space and a complementary kernel, giving the factor J_q(d). This counts connection sets, not graph isomorphism types.

## Exact asymptotic normalization

Write k=r−d/2. The exponent in the leading part of the summand is 2r(d−r)=d²/2−2k². The ratio [d choose r]_q / q^(r(d−r)) tends, for each fixed k, to

    C_q = ∏_(j≥1)(1−q^−j)^−1,

and is bounded by that value uniformly over all ranks. Summation against the discrete Gaussian gives

    q^(−d²/2) J_q(d) → C_q Σ_(k∈Z+1/2) q^(−2k²).

This gives the exact constant multiplying the leading matrix-factor growth, as well as the limiting rank law, by dominated convergence. Restricting to the two central idempotents in each matrix pair loses that Gaussian band of ranks; it discards an exponential number of valid silent banks rather than merely quotienting by an orientation choice.
