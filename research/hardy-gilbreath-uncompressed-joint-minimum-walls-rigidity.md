# Jointly minimal reflected walls are rigid before compression

[Gauss's odd disjoint-union reduction](https://github.com/eliottcassidy2000/math/blob/0ee1973baf8d56c3099f7652f3f236d6030daf99/research/gauss-gilbreath-reflected-pascal-disjoint-union-generator-infinite-frontier.md) gives the large-degree report frontier and classifies the compressed minimum. An independent rigidity statement holds for **every** degree d≥3: if a complement-invariant binary mismatch function on m address bits simultaneously has minimum possible support 2^(m−d) for its degree d and the balanced report count F(d+1), then it already uses exactly d+1 active named bits. On them it is a balanced pattern or its complement. No high-dimensional lift ties the joint minimum. Here F(n)=2^floor(n/2)+2^ceil(n/2)−2.

## Why minimum support is affine

The standard Boolean weight bound follows by splitting one variable in a top monomial and induction: a nonzero polynomial of degree ≤d has at least 2^(m−d) ones. At equality, every affine hyperplane splitting the support nontrivially divides it exactly in half, by applying the bound to both restrictions. Thus after translating any support point to zero, all Fourier coefficients of the uniform measure on the support are either zero or one: one precisely when the corresponding character is identically one on the support. This is the annihilator of its span, so Fourier inversion makes the measure uniform on that span. Consequently the original support is an affine flat of codimension d.

Write it Ax=w, with rank d and A·1=0 because the flat contains antipodal pairs. Put a basis of d columns into identity form. The remaining nonzero columns have XOR equal to the all-one column; zero columns are inactive. Identifying all the remaining active variables with one bit t produces precisely the pair x_i+t=w_i on d+1 bits. This has at least F(d+1) report monomials, minimized for a balanced w together with t=0 and its complement. Under the identification the monomial count cannot increase.

## Equality before compression

The top-degree monomials of the flat indicator are exactly the d-column bases, since the coefficient is the corresponding determinant in characteristic two. If two extra columns share a nonzero basis coordinate, each can replace the same basis column. Those two distinct degree-d monomials become the very same monomial after identifying the extra variables. Cancellation strictly decreases the count. Equality in the compressed lower bound is impossible.

Otherwise the extra column supports are pairwise disjoint. Their XOR being all-one, they partition the basis coordinates. The uncompressed flat indicator then factors into independent blocks: one extra variable plus the basis variables it controls. Let the block sizes be g_i≥2. Each block selects one complete bit pattern or its complement, and costs at least F(g_i) monomials. Disjoint blocks make those counts multiply. For a,b≥2,

    F(a)F(b) ≥ F(a+b−1),

strictly except a=b=2. For a=2 use F(b+1)≤2F(b), strict for b≥3; for a,b≥3 use F(a)F(b)≥2^((a+b+2)/2) and F(a+b−1)≤3·2^((a+b−2)/2). Combining blocks, their effective compressed width is Σg_i−(number of blocks−1)=d+1. Equality with two or more blocks therefore occurs only for two size-two blocks, which is d=2. For d≥3 there is one block, of size d+1, with a balanced pattern as claimed. The exceptional two-XOR product at d=2 really is a joint extremizer on four active variables.

With m available bits and d≥3, the number of such distinct joint extremizers is binom(m,d+1) times binom(d+1,floor((d+1)/2)), halved when d+1 is even (then every balanced pattern and its complement appear in the same count). This result classifies simultaneous support-and-report minima. It does not assert that every minimum-report strip, with no restriction on support weight, has minimum support. The latter report-only question is the one to which [Ellis–Sudakov](https://arxiv.org/abs/1010.4877) is applied in the large-degree proof. Both stay in the binary-strip model, not a proof on consecutive primes.
