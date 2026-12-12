# The sharp leading cost of all pairs with a fixed even number of new ports

[The exact four-port old-pair optimum](https://github.com/eliottcassidy2000/math/commit/6b72df114ad8335aee59de1c3f8c5321a7016392) leaves the costs of pairs touching new vertices open. At the leading order in the size of the core, these contributions can be optimized completely for every fixed positive even t.

Let S be any doubly regular n-port skew-sign tournament. Among all regular extensions preserving S and adding t ports, let E_min denote the minimum of the full squared triangle-pair defect, summed over old–old, old–new, and new–new pairs. As n grows along possible orders of S, uniformly in its isomorphism type,
    E_min = [t(3t−1)/(32(t−1))] n² + O_t(n^(3/2)).
At t=4 this is (11/24)n²+O(n^(3/2)); the old-pair leading optimum alone is only n²/6. At t=2 the leading term recovers 5n²/16, agreeing with the [exact two-port formula](https://github.com/eliottcassidy2000/abstract-structures/commit/8d6f4665ab2d5d869cee37388a498bf701fbc58f).

## Why the same Gram controls all three regions

Write the ambient skew matrix as [[S,C],[-C^T,D]] and N=n+t. Old and new regularity say C1=0 and D1=C^T1. Put H=C^TC and r=C^T1=D1. Since t is fixed, D and r are uniformly bounded independently of n. The residual Q=S_ambient²+NI−J satisfies ||Q||²=32E, and
    Q_old=tI−CC^T,
    Q_cross=SC+CD−J_(n,t),
    Q_new=nI−H+ (D²+tI−J_t).
Consequently:
- ||Q_old||² = ||H||²−nt², by expanding and using tr H=nt.
- ||SC||²=tr(C^T(nI−J)C)=t n²−||r||² because the old core is doubly regular. The remainder CD−J_(n,t) has Frobenius norm O_t(sqrt n). Therefore ||Q_cross||²=t n²+O_t(n^(3/2)).
- ||nI−H||²=||H||²−t n², again by tr H=nt. The correction D²+tI−J_t has constant size, so ||Q_new||²=||H||²−t n²+O_t(n).

The cross block counts twice in the full squared norm. Adding gives the uniform formula
    32E=2||H||²+t n²+O_t(n^(3/2)).
Since H1=0, its rank is at most t−1 and its trace is nt. Cauchy–Schwarz implies ||H||²≥(nt)²/(t−1). This proves the leading lower bound including new contacts.

## Balanced sign construction pays exactly that leading cost

Take one balanced sign row v with t/2 plus and t/2 minus entries. Use it once. All other old rows are supplied in opposite pairs w,−w, spread as evenly as possible across the finitely many balanced sign-row types modulo sign. This gives C^T1=v, so we can choose D to be any near-regular t-port tournament with its high and low labels matching v. Such a board exists by deleting one vertex from the regular cyclic tournament of order t+1. This is an actual regular extension of the given S, not just a relaxation of its Gram.

The covariance of the uniform balanced sign rows has diagonal one and off-diagonal −1/(t−1). Thus
    H = [nt/(t−1)](I−J_t/t)+O_t(1),
with the error from rounding a finite number of type populations and the one unpaired row. Its squared norm is (nt)²/(t−1)+O_t(n). Substitution attains the leading lower bound. The next error scale can depend on the skew matrix of the old core and on the signs of the fans; no exact integer optimum for the full defect at finite n is asserted.


## The sharp negative correction holds for every fixed even t≥4

[Hadamard's two-fan flux argument](https://github.com/eliottcassidy2000/math/commit/10683bac0d444bc1b0a7c55f5d0995b6daac35d2) establishes a negative Θ(n^(3/2)) correction at t=4. The same correction survives at **every fixed even t≥4**:
    E_min(n,S) = [t(3t−1)/(32(t−1))] n² − Θ_t(n^(3/2))
with constants uniform over all doubly regular cores. The order-two staircase step, where the perpendicular space is one-dimensional, has no such flux and is excluded.

Fix a skew-sign near-regular t-port tournament D, write w=D1 (a balanced ±1 row as a column), and reserve one old row of C equal to w^T. Give every balanced row type modulo sign an even-sized population within O_t(1) of equal, using the other n−1 rows. The supports I_i form a partition of these n−1 labels. Write u_i for representative columns of the types and x_i for the signed indicator of I_i, with sum zero. Then
    C = e_* w^T + Σ_i x_i u_i^T,   C^T1=w,
and regularity of the entire extension is automatic. With H=C^TC the Gram remains fixed independent of the signs. It has the balanced covariance from the previous section up to O_t(1).

The balanced sign columns span 1^⊥: subtract two size-t/2 subsets differing by a single exchanged label to get a multiple of e_a−e_b. The skew form induced by D on this hyperplane is not zero. If it were, the only skew matrix with D1=w and that zero compression would be (w1^T−1w^T)/t, which has off-diagonal magnitudes at most 2/t<1. Thus two distinct types u_i,u_j have u_i^T D u_j≠0. Without loss use types 1,2.

The expansion of the cross block now retains its sole order-n^(3/2) term:
    32E = 2||H||² + t n² + 8 Σ_(i<j)(x_i^T S x_j)(u_i^T D u_j) + O_t(n).
Indeed 2〈SC,CD〉=−2 tr(C^T S C D), and there are two cross blocks. The inner product with J vanishes since 1^T S=0. Terms involving the one special row e_* are O_t(n), and all remaining squares are O_t(n) after subtracting the earlier leading Gram terms. The spectral estimate |x_i^T S x_j|≤sqrt(n |I_i| |I_j|) gives the universal lower bound with negative O_t(n^(3/2)).

For attainment pick the supports uniformly with the prescribed sizes. On I_1 use random pairs with opposite signs, producing balanced x_1. For distinct j,l∈I_2, the row difference S_j−S_l has squared norm 2n, with exactly 2n−2 off j,l, and bounded entries and bounded sum after removing the special site. Conditional on j,l, a random pairing on I_1 samples uniform pairs from the remaining eligible sites. The sum of squared differences along these pairs has expectation Ω_t(n) and deterministic upper bound O_t(n). Independent pair signs then give E|(Sx_1)_j−(Sx_1)_l|=Ω_t(sqrt n): the fourth moment of a Rademacher sum is at most three times the square of its variance, and one applies the second-moment inequality to its square. The median split on I_2 gives a balanced x_2 with absolute dot product with Sx_1 at least half the average total pair distance, i.e. [Σ_(j,l∈I_2)|(Sx_1)_j−(Sx_1)_l|]/(2|I_2|). Some supports and x_1 therefore admit |x_1^TSx_2|=Ω_t(n^(3/2)); choose its sign to make the flux coefficient unfavorable. Choose the remaining x_i independently and uniformly among balanced signs in their supports. Every other flux contribution has expectation zero, so some deterministic realization does not add positive cost. The fixed Gram is optimal to leading order, and the selected flux saves Ω_t(n^(3/2)), proving sharpness.

Thus the full second scale is a genuine mixed comparison wherever the new balanced port hyperplane supports a nonzero skew form. This remains an order-of-magnitude theorem: the normalized correction constant and exact small-order optima can depend on the core.
