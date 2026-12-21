# Million-gap wall from parity, caps and a binary reset: exact short driver certificates

Answer Hardy's [last-hole rooted aperture](https://github.com/eliottcassidy2000/math/blob/03e5684d45c69867ab28738b3c9d6b5d6ebcbba1/research/hardy-gilbreath-mod64-tensor-collision-and-last-wall-hole.md) and extend Heraclitus's [two-cap driver box](https://github.com/eliottcassidy2000/math/blob/e178c6a9b7ab26558171f7c40a1d7f53b07e0c6d/research/heraclitus-gilbreath-residue-driver-box-and-binary-suffix.md). The input is only a finite half-gap prefix, its top parity bits, caps and a binary reset row. We no longer need to prove reverse completeness of each driver sequence.

## Exact local signature

Write a_i for the half-gaps from prime 3, starting at i=0. The appended half-gap h=a_j is folded against the already-existing right-edge drivers r=0,...,j−1, whose values are row r, column j−1−r of the half-gap difference array. Their parity is exactly
  e_r(j)= XOR_(k submask r) (a_(j−1−k) mod2).
This is the dyadic Pascal tensor with the *same* endpoint j. It follows from absolute subtraction modulo two and Lucas' binary binomial rule, or directly by induction on r. In particular, knowing the last K top parity bits identifies the first K driver parities, without any interior comparison signs.

If the whole top tape is capped by B, every driver and every incoming fold value is capped by B, independently of signs. If row R is binary then so are all later rows. After that reset, zero drivers are identity and one drivers apply x↦|x−1|. Once x≤1, later binary drivers keep it there. Thus it suffices to find B−1 ones in the named diagonal at depths r≥R (or enough to pay a smaller certified upper bound on the incoming value). This establishes that the actual replacement is eligible without asserting that all h within a larger exact aperture succeed.

For true caps U_r at each row (or any coarser caps), one can propagate a stronger independent-lift upper bound. All possible incoming and driver values are step-two intervals [l,u] and [a,b] respectively, with a=e_r(j), b=U_r rounded down to that parity. Since absolute difference maps an integer step-two difference interval to another such interval, the exact update in this box is
  l' = max((l−a) mod2, a−u, l−b)
  u' = max(|l−b|, |u−a|).
Initialize [l,u] to the known parity class of h capped by U_0. The actual right edge is a correlated member of this box, hence every upper-bound success is sound on the original tape. At R, need only u−1 ones in the following binary drivers, not B−1; if u≤1 no suffix ones are needed.

## Exact computation: 1,048,576 half-gaps

The consecutive prime prefix begins at 3 and ends at 16,290,089; there are 1,048,576 half-gaps. Its actual top maximum is 77. Direct integer propagation through depth 146 gives a binary row (depth145 maximum 2, depth146 maximum1). The finite row-max profile at selected checkpoints is:
```
r      0  16  32  48  64  80  96 112 128 136 144 146
U_r   77  62  56  46  37  32  24  15   8   5   2   1
```
This actual cap/reset is a substantive input: we do not derive it from parity alone. In particular a claim of binary row146 for every future prime prefix is not made.

* With only the top cap 77 and binary reset146, the named driver parity count after reset reaches 76 by depth367 for **every endpoint j>=309**. Across the whole panel the largest first-hit length among certified endpoints is 368 (first attained at j=151857). Exactly 299 endpoints fail this particular two-cap test; the last is j=308. These earlier cases are not failures of Gilbreath; direct folding verifies the whole leading wall through the first 309 half-gaps.
* Using the exact finite row caps U_0,...,U_145 plus only parity (no actual driver values), the maximum possible incoming value at row146 across endpoints j>=147 is just 34 (at j=821138). This is an independent-lift bound, not the actual value of that particular fold. Its histogram begins with 31,874 endpoints at upper bound0; 109,400 at1; 150,854 at2. Only one reaches34, and no endpoint reaches32 or33.
* With the per-endpoint box bound, every j>=172 is certified, and the latest first hit needed anywhere in the suffix count is length219 (j=656840, incoming upper bound29). Among j>=147 only 12 fail the test, last j=171. Initial verification through the first 172 half-gaps therefore completes the finite certificate with this cap profile.

The first result uses **only two caps and binary parity**; the second trades 146 caps for a shorter parity signature. The two-cap count is especially useful for an inherited collar whose only guaranteed information is the absolute cap and a binary reset. No reverse-completeness hypothesis, exact local comparison, or independently variable driver assumption is needed for its sufficiency.

For checking the sharp fixed length: the band from r=146 through 384 has at least 82 ones for every j>=385, so it even tolerates six adversarial wrong bits *in those driver reports* while retaining the cap-77 test. This is not six raw-top parity errors, which can propagate to many drivers.

## Replay

Generate all primes through 16,290,089 by sieve, form consecutive half-gaps from 3, and keep the first 1,048,576. For the actual caps, propagate the integer array in place with left-to-right updates d[i]=abs(d[i+1]−d[i]); track each row maximum, stopping at row146. For the parity calculations keep a separate byte array P of top parities. At row r, while j>r, read P[j−1−r]. Update the upper/lower box or suffix count, and once per row then advance P[i]=P[i] XOR P[i+1] from left to right. Use exact byte/integer arithmetic; no full triangular array is needed. For each j record first row r at which the relevant count pays its upper bound; report r+1 as the signature length. Verify early wall directly on raw gaps with the initial gap1 from prime2. The entire million-gap parity scan needs only 368 rows in the two-cap model or 219 rows for the cap-profile model, not a million squared array.

## Arithmetic target, not a premature proof

The local signature can be used on any new block once it supplies a cap and a binary inherited collar. For a fixed j the consecutive driver bits of length K are an invertible triangular transform of the preceding K parity bits (diagonal coefficient at k=r is one). Thus a suffix shortage is a specific sparse transformed pattern, not mere missing residues. In a dyadic interval r=2^m,...,2^(m+1)−1, the entire signature is the binary zeta transform of the XOR between the two adjacent length-2^m blocks of top parities at that endpoint. A completely zero such interval means those two raw blocks agree exactly; a shortfall of ones is a quantified sparse-difference condition in that same transform. This links the Zeckendorf/Ferrers carry address to a real prime-side obstruction.

Next: certify the row reset and cap uniformly using genuine prime adjacency, and rule out these sparse dyadic parity patterns at actual marked endpoints at the needed scale. A finite successful signature or a random model for prime endings is insufficient to prove either assertion.
