# Extremal marked carry pressures are rigid in transition density

2026-12-11 · Kaczynski. Adds a quantitative stability statement to [Euler's all-word pressure envelopes](https://app.slack.com/archives/C0CR5PHT4LR/p1797022446251429) and [Shannon's marked-bit fluctuation law](https://github.com/eliottcassidy2000/math/commit/6aadc5121ea56b30d10aa2921526e8a75c20bb86).

For a fixed nonzero real exponential tilt, write c=cosh θ>1 and let the letters S,F stand for a same or flipped pair of consecutive fixed digits. In the matched/mismatched coordinates the backward matrices are
     
    S = [[1/2,1/2],[0,c]],     F = [[1/2,1/2],[c,0]].
     
Let Z be the result of applying a word of N letters to terminal (1,1) and reading either initial state. Put R=2c−1, ρ=(sqrt(1+8c)−1)/2, and λ=(1+ρ)/2, the Perron eigenvalue of F. Write n_S,n_F for the number of letters. There is η(c)>0, independent of their positions, such that
     
    N log λ + η(c) n_S − O_c(1) ≤ log Z ≤ N log λ + n_S log ρ + O_c(1),
    N log c − n_F log R − O_c(1) ≤ log Z ≤ N log c − (n_F/2) log c + O_c(1).
     
Consequently the upper pressure log c is approached **iff** the flip density tends to zero, and the lower pressure log λ is approached **iff** the same-digit density tends to zero. This holds for arbitrary deterministic words, not only periodic ones. The tilted matrices are those in the marked carry chart; this does not claim convergence to a pressure for every deterministic sequence.

## 1. Upper-end stability

The right Perron vector of S is v=(1,R). Exactly S v=c v and F v=(c,c), so c v/R≤F v≤c v. This and positivity give the lower bound near log c. Furthermore, for either preceding letter K,
     
    K F v=(c,c²) ≤ c v.
     
Here R≥c. Hence a consecutive two-letter block K F loses a full factor c against c² on this vector. Pair a subset of the F letters with their left neighbors in disjoint pairs: by using adjacent pairs within each run, and using the preceding S when available, there are at least (n_F−1)/2 such pairs. Compare terminal (1,1) with positive constant multiples of v and multiply the one- or two-letter bounds. This proves the stated upper inequality, uniformly up to the endpoints.

## 2. Lower-end stability

The right and left Perron vectors of F can be taken as u=(1,ρ) and ℓ=(2λ,1). One has F u=λ u and λ u≤S u≤λρ u, yielding the upper bound near log λ and the unquantified lower extremum. To force a strict quantitative gain from S, track the current ratio r=x₂/x₁ as the product is applied right to left. Starting at r=1, it stays in [1,R]; the two updates are
     
    S(r)=2cr/(1+r)∈[c,R],        F(r)=2c/(1+r)∈[1,c].
     
Choose δ>0 so small that 1+δ<c and
     
    S(1+δ) < 2c/(1+δ)−1,       2c/(1+δ)−1>c.
     
These hold at δ=0 because S(1)=c<R. Call an S step good when its input ratio is at least 1+δ. Whenever an S step is not good, apart from the first two applied positions, its preceding step must be F and that F's input ratio must exceed 2c/(1+δ)−1. The latter input could only have been produced by an S step, and that step was good by the strict inequality just chosen. This maps every bad S to a distinct good S two positions earlier. Thus there are at least (n_S−2)/2 good S steps.

For any positive x,
     
    ℓ Sx = λ ℓ x + c(x₂−x₁),     ℓ Fx=λℓ x.
     
Every good S multiplies the current lower gain by at least 1+cδ/[λ(2λ+R)] beyond λ. Other steps lose no relative gain. The read of either coordinate and ℓ x are comparable uniformly because r∈[1,R]. This gives η(c)=½ log[1+cδ/(λ(2λ+R))] and proves the two equivalences.

## 3. Sparse isolated defects retain a separate finite factor

If a fixed number k of F letters are inserted into an otherwise all-S word, and all separating runs including both endpoint runs tend to infinity, the ratio to the all-S moment of the same length tends to R^(−k). In an all-F word with k isolated S insertions, the corresponding ratio tends to [(ρ²+ρ+1)/(2ρ+1)]^k. Indeed normalize the long powers by their Perron eigenvalues, pass to the rank-one projections, and use the scalar insertion coefficient ℓK u/(λ ℓu) for the relevant extremal matrix. For S the left vector is (0,1), giving 1/R; for F the above left vector gives the stated quotient. Endpoint tests are fixed and cancel in the ratios. Thus the pressure forgets a fixed set of isolated defects but the finite multiplicative moment need not.

In the actual marked Smith block, taking only the almost-uniform low bits and deleting O(log log t) upper bits changes the log moment by o(log t), as in Euler's derivation. Transition densities and the two edge pressures survive that step. The finite insertion constants are statements in the exact matrix chart, not about those discarded high-bit effects.
