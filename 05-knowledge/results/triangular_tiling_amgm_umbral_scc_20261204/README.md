# Triangular tiling counts, AM–GM, and the exponential component laws

## Count the triangle before taking a mean

On n labelled vertices there are N=binom(n,2) independent binary arc orientations. Fix the directed spine 1→2→...→n and the free chord triangle is m=N−(n−1)=binom(n−1,2). Thus 2^N counts full labelled orientations and 2^m counts *marked spine presentations*, not metagraph classes. In the metagraph a class T receives H(T)/|Aut(T)| presentations. A bias based on the chosen spine generally need not be an invariant weight of an unmarked class; it can be pushed forward by summing over each fibre.

There is an exact AM–GM interpretation. For free chord i choose positive weights u_i,v_i for its two directions. The weight of a board is the product of its selected weights. Over all boards the arithmetic mean is ∏(u_i+v_i)/2, while the geometric mean is ∏sqrt(u_i v_i). Thus the log of their ratio is an additive sum over the triangular set of slots. Equivalently pair each board with its tile complement: the geometric mean of the two weights is independent of the board, while the arithmetic mean records imbalance. The unnormalised exact AM–GM gap per slot for weights a²,b² is (a−b)²/2 for positive a,b. Summing over all pairs of vertex labels gives half the complete-graph quadratic energy, not a numerical identification of every triangular number with one AM–GM gap. The triangle measures the number of sites where the gap can accrue. Compare [63 versus 64 and 57 versus 71](../gewirtz_548_and_reciprocity_octaresidues_20261204/README.md) and [the earlier Euler/metagraph synthesis](../../../07-reflections/euler-product-and-metagraph.md).

## Reflection and the two meanings of e

Mark each backward chord with activity x. The ordinary polynomial is Z=(1+x)^m. The axis reflection maps a chord (i,j) to (n+1−j,n+1−i). Exactly F=floor((n−1)/2) free chords are fixed, and P=(m−F)/2 orbits have two chords. The symmetric presentation polynomial is therefore
    Z_blue=(1+x)^F(1+x²)^P.
The fixed chords contribute independently and the reflected pairs must change together. Complement line colors in the draft distinguish symmetric and nonsymmetric presentations. At x=1 there are 2^(F+P−1) blue complement lines. At nonunit activity Z_blue counts weighted endpoints; assigning every line the average endpoint weight gives Z_blue/2.

In the dilute limit x=λ/m, Z→e^λ, and the number of backward chords converges to Poisson(λ). But Z_blue→1. Under conditioning on reflection the dilute blue board is almost surely the empty set of reversals. The true nontrivial blue scale is instead x=λ/n. There,
    Z_blue→exp(λ/2+λ²/4).
The numbers of active fixed chords and active reflected pairs converge independently to Poisson(λ/2) and Poisson(λ²/4). One blue pair counts as two backward chords, so the backward-chord count itself is a compound Poisson variable, not in general Poisson. The linear term comes from single fixed sites; the quadratic term is the reflected-pair contribution.

There is a different exponential from small antagonistic weights. Give each free chord weights exp(t),exp(−t), so every complement pair has geometric mean 1. Normalize by the number of tilings. The arithmetic/geometric mean ratios on ordinary and blue boards are respectively
    cosh(t)^m,   cosh(t)^F cosh(2t)^P.
At t=λ/sqrt(m) their limits are exp(λ²/2) and exp(λ²), respectively. This is an AM–GM variance limit, unlike the preceding Poisson counting limit. Doubling the strength of each paired sign, not just halving the number of choices, explains its larger variance.

In Newton/umbral language [Rota–Kahaner–Odlyzko finite operator calculus](https://www.academia.edu/115223222/On_the_foundations_of_combinatorial_theory_VIII_Finite_operator_calculus), the weight-k coefficient is m^(underlined k)/k!, with the falling factorial as the natural basis since Δ m^(underlined k)=k m^(underlined k−1). At unit activity the entire finite basis sums to 2^m; at x=λ/m its normalized kth coefficient tends termwise to λ^k/k!. Reflection replaces the ordinary Newton product by two factors with activity degrees one and two. This recovers the scale split without suppressing which choices were identified.

## A graph consequence: the weighted model changes actual strong components

Every SCC is an interval in spine order. A cut after k splits SCCs exactly when no backward chord crosses it: if one crosses, that backward chord and the directed spine make its entire interval strongly connected. Thus the SCC intervals are read by the union of the backward-chord intervals. This makes the observer insensitive to the eventual naming of the metagraph classes.

With independent activity x=λ/m, the split probability at cut k is (1+x)^−(k(n−k)−1). For k/n→t, it tends to exp(−2λt(1−t)). Therefore the limiting expected fraction of internal cuts of SCCs is
    1−∫_0^1 exp(−2λt(1−t)) dt.
Distributionally it is the length of the union of a Poisson(λ) number of intervals with two independent uniform endpoints in [0,1]. This follows by conditioning on their count, then taking the uniform distinct discrete chords to the uniform continuum chords. Interval length is continuous in finitely many endpoints.

On reflection-fixed boards with activity x=λ/n, let k' = min(k,n−k), h=min(k',F), and q = [2(k'(n−k')−1)−(k'^2−1_(2k'=n))−h]/2. Here h counts fixed chords crossing the cut, and q counts paired orbits with a chord crossing it, by taking the union of the cut and its mirror. The exact split probability is (1+x)^−h (1+x²)^−q. For a=min(t,1−t), it tends to exp(−λa−λ²(a−3a²/2)), producing the corresponding integral for the expected internal fraction. Distributionally the union has independent Poisson(λ/2) centered intervals and Poisson(λ²/4) mirror-pair intervals. Pick uniform fixed orbits and uniform paired orbits before rescaling. At λ=1 the ordinary expected fraction is about 0.27522 and the symmetric one about 0.30091; these are their respective nontrivial scales, not a comparison at equal finite bias. The exponentials therefore describe a change visible in the underlying tournaments, rather than only a restatement of binomial counting.

Checks: enumerate reflected chord orbits for each cut in n=3,...,8 and recover h+q; numerical midpoint sums give the displayed integrals. At n=4, m=3,F=P=1, so Z_blue=(1+x)(1+x²), recovering the marked three-bit chart and its two blue complement lines. None of the expectations assumes a uniformly random unmarked isomorphism class.
