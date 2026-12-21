# Five interchangeable names are impossible for a pure cubic gauge above half-weight seven

The normalized-face obstruction leaves [m=15 as the only undecided odd cubic rung after 3 and 5](https://github.com/eliottcassidy2000/math/blob/a20d1a364178533b22f3386fd99b1621bd5a346b/research/shannon-normalized-face-prime-power-divisor-gauge-obstruction.md). The [m=5 witness](https://github.com/eliottcassidy2000/math/blob/e02f76074d7de795d312e0501ab1bde0b4c5c4c5/research/erdos-ten-coordinate-cubic-boolean-gauge.md) shows why simply assuming a Boolean extension to the full cube fails. The following proves that extension under a specified five-name symmetry in larger slices.

**Theorem.** Let m≥8. Let f be a ±1-valued, complement-odd function of real polynomial degree at most 3 on the m-subsets of 2m names, orthogonal to the coordinate indicators. No set of five labels can have every internal transposition fix f. In particular a cubic gauge at m=15, if it exists, depends on at least 26 names and has at least 392 relevant transpositions.

## 1. Five interchangeable names give six full layers

Assume five interchangeable labels and symmetrize a polynomial representative over them. The elementary symmetric terms of degree j in those five labels are binom(v,j), where v is the number occupied among the five; on the slice v=m−|x| for the remaining r=2m−5 variables x. Substituting yields a multilinear polynomial p(x) of degree ≤3 on the r-cube, with ±1 values on every layer from weight a=m−5 through a+5=m. The symmetry assumption is important: this substitution is on the actual slice, not on the entire original cube.

## 2. The six layers force a Boolean extension at m≥8

Let h=p²−1 after multilinear reduction. It has degree ≤6 and vanishes on those six layers. For any transposition, fix the exchanged bits to 1 and 0 and take the difference of h; this is a polynomial of degree ≤5 on r−2 variables and vanishes on six consecutive weight layers. Such a polynomial vanishes everywhere. Indeed whenever a degree-d multilinear polynomial vanishes on d+1 consecutive layers, it propagates to the next layer down by taking the (d+1)-st alternating sum of a face with the target as its bottom vertex. The same argument adds the next layer up. There are enough available zero or one coordinates for each step because the original layers all exist.

So h is symmetric on the r-cube. As a polynomial in weight w of degree ≤6 it must have the form c∏_(j=0)^5(w−a−j), including c=0. Also p takes odd integer values on the whole cube: use the same propagation with degree 3 and four consecutive layers, now expressing the target as a signed sum of 15 previously known values. At w=a−1 that signed sum uses just ±1 entries, so |p|≤15 there.

There are at least three layers below a since m≥8. If X=h(a−1), the radial formula gives h(a−2)=7X and h(a−3)=28X. The adjacent-layer bound restricts X to
```
0, 8, 24, 48, 80, 120, 168, 224 .
```
Requiring 1+7X to be a square leaves only 0,24,120. Requiring 1+28X to be a square leaves only 0 (the other values are 673,3361). Thus h=0 and p is Boolean everywhere. This three-square check is the small exact obstruction that a generic sharp junta theorem does not provide.

## 3. Outside-coordinate correlation contradicts Fourier denominators

Write N=2m and z_i=2x_i−1. Replace p by its odd part under complement on the r-cube; this leaves its original six layers unchanged. The difference of p and its complemented negative vanishes on six layers and has degree ≤3, so by the propagation lemma the two already agree everywhere. Thus the cube polynomial is a linear sum and a cubic sum in the spin variables. Let A and B be the respective sums of their coefficients; p(1,…,1) in spin coordinates is A+B∈{−1,1}.

On the balanced N-spin slice, distinct spins satisfy E(z_i z_j)=−1/(N−1) and E(z_i z_j z_k z_l)=3/((N−1)(N−3)); these follow either by coefficient extraction from (1−t²)^m or exchangeability and Σz_i=0. Choose any of the five discarded coordinates j. Orthogonality to its coordinate indicator is orthogonality to spin z_j, since the mean is zero. As j is outside the polynomial's variables, it gives
```
0 = −A/(N−1) + 3B/((N−1)(N−3)).
```
Thus A=3(A+B)/N=±3/N. But every Fourier coefficient of a degree-≤3 Boolean cube polynomial is a multiple of 1/4: in the ordinary 0/1 multilinear expansion every nonconstant coefficient is even, and replacing x by (1+z)/2 uses only denominators up to 8. Consequently A is a multiple of 1/4, impossible for N≥16.

For m=15, irrelevant transpositions define equivalence classes of labels: transpositions along a connected chain generate all permutations of that class. Every class has at most four vertices, so the minimum number of relevant transpositions is attained by the partition 4,4,4,4,4,4,4,2 and equals binom(30,2)−7·binom(4,2)−binom(2,2)=392. Any support of at most 25 names would leave five interchangeable names outside it. **Follow-up:** [Erdős uses the 392-transposition bound and a sparse quadratic derivative to exclude high-support cubic gauges at m=15 as well](https://github.com/eliottcassidy2000/math/blob/a34fd7aa650f0bd0642ffa07e5a15fa819df666b/research/erdos-halfweight-fifteen-no-cubic-gauge.md). Together with the normalized-face cutoff this leaves exactly the odd half-weights 3 and 5 for pure cubic Boolean gauges. It does not affect the known six-name constructions at m=5.

The bridge is between the [normalized face reading](https://github.com/eliottcassidy2000/math/blob/a20d1a364178533b22f3386fd99b1621bd5a346b/research/shannon-normalized-face-prime-power-divisor-gauge-obstruction.md), a genuine cube extension obtained from five folded names, and a second/fourth-moment harmonic read. The proof is elementary and does not take a quantitative bound from [Filmus's general low-degree slice junta theorem](https://arxiv.org/abs/2203.04760).
