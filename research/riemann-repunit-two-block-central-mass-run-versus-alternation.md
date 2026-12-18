# Full support hides a growing multiplicity gap on the binary repunit wheel

At modulus q=2^L−1, take two binary blocks of L positions, with exactly L ones in all. The [carry-poset support theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/088faee47dfaab747488aa81f6d72ba9436bbcc3/abstract-concepts/repunit-carry-poset-exact-digit-sum-spectrum.md) says every residue occurs. Their multiplicities need not stay within any fixed factor: cyclic residues with just one run of ones can have asymptotic count 2^L/3, while a cyclic alternating residue has count asymptotic to 2^L √(3/(4πL)). This compares two **nonzero** residues at the same exact histogram.

## Exact transfer

For a nonzero canonical residue a, write its L digits a_i, and write e_i∈{0,1} for the cyclic carries with column sum c_i=a_i+2e_(i+1)−e_i. These are all possible carries: rotate the evaluated column word so its corresponding integer lies between 0 and 2q; subtract the rotated canonical value in (0,q), then divide by q to recover the carry, an integer in {0,1}. The choices within each column have weight 1,2,1 for c_i=0,1,2. Thus for a total word weight W the desired multiplicity is
```
[z^(W−wt(a))] tr ∏_i M_(a_i)(z),
M_0(z)=[[1,z],[0,2z]],   M_1(z)=[[2,0],[1,z]].
```
The power of z counts each next carry once.

If the canonical bits consist of z₀ zeros followed by o ones cyclically, with both positive, a nonconstant carry has a single stretch of ones. It contains h initial positions of the one-run, with 1≤h≤o, and W−o−h final positions of the zero-run, with 0≤W−o−h≤z₀−1. Each such choice has weight 2^(W−2h). The constant carries give the two endpoints separately, with counts 2^o at W=o and 2^z₀ at W=o+L. In particular at W=L the nonzero-residue count is exactly
```
Σ_(h=1)^(min(z₀,o)) 2^(L−2h) = (2^L−2^(L−2 min(z₀,o)))/3.
```
Balanced runs realize asymptotic count 2^L/3. No claim is made that a one-run residue maximizes the count.

## Alternating residue

Set L=2r and take (01)^r, W=L. The count is [z^r] tr A(z)^r with
```
A(z)=M_0(z)M_1(z)=[[2+z,z²],[2z,2z²]],    det A(z)=4z².
```
At z=1 the eigenvalues are 4 and 1. Write Λ(u) for the eigenvalue near 4 of e^(−u) A(e^u). Its trace is 1+4 cosh u, and its determinant is 4. Hence (log Λ)′(0)=0 and (log Λ)″(0)=4/3 from Λ+4/Λ=1+4 cosh u. For θ≠0 mod 2π the entrywise absolute value of A(e^(iθ)) is bounded by A(1) and strictly smaller in its first entry. A(1) is strictly positive, so its Perron root strictly bounds the spectral radius away from θ=0, uniformly on any closed arc excluding zero. In the Cauchy coefficient integral the centered dominant term is therefore Gaussian, with variance parameter 4r/3. The other eigenvalue gives an exponentially small contribution near zero. Thus
```
[z^r] tr A(z)^r ∼ 4^r / √(8πr/3) = 2^L √(3/(4πL)).
```
The ratio of the balanced one-run count to the alternating count grows as √(4πL/27). Relative to the uniform average binomial(2L,L)/(2^L−1), the alternating count instead tends to the constant √3/2, while the balanced one-run count is larger by order √L. A fixed suffix permutes the addressed residues, not these multiplicities.

The relation to the [Tu–Deng carry framework](https://arxiv.org/abs/1707.07945) is exact: complementing the second block turns the central count into a same-Hamming-weight test under cyclic addition, retaining both endpoint word representatives. The asymptotic above is for one explicit residue family, not a theorem about all residues or a prime-weighted estimate.
