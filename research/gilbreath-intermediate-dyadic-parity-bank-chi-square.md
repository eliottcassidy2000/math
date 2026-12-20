# Exact chi-square for the intermediate dyadic endpoint bank

[Euler's first extra dyadic read](https://github.com/eliottcassidy2000/math/blob/9710f4f02a7034a4be2b6c94a7019cdbd5c35b3f/research/euler-gilbreath-first-extra-dyadic-read.md) adds one character to the paired bank. The same conditional calculation gives an exact relative chi-square divergence for **every** number of extra reads, using [Shannon's Pascal weight enumerator](https://github.com/eliottcassidy2000/math/blob/5d166ace89017e7dfbb9ebf5020e5aa68fdfec45/research/shannon-gilbreath-dyadic-terminal-parity-audit-law.md) and the [marked-coordinate derivative](https://github.com/eliottcassidy2000/math/blob/b2f838589475305e73e54d56542f9a6a124009b2/research/gilbreath-residue-terminal-exact-endpoint-derivative.md).

On the dyadic endpoint slice take B=2M independent residue pool signs, each of mean t except the marked pool at zero of mean a. Consider k=M+r+1 total terminal reads counting the apex, where 0≤r<M. The nonapex register consists of the M pair products between opposite halves and r more named products of first-half signs, after an invertible binary change of observations.

To verify the form, the nonapex residue masks are the first M+r Boolean monomials on the low index bits, masks indexed 0,…,M+r−1 against the n-residue convention. The first M span all patterns of the shape (F,F) in the two halves. The additional r involve the high bit and can by choice of complemented bit be taken as (G,0), where G lies in the prefix monomial bank of dimension r on M sites. Thus after revealing the pair products T_i, the first-half signs are conditionally independent and the extra readout is the prefix Pascal bank on those signs. No distributional independence of the output rows is assumed.

Let Q denote the law keeping the **actual** pair-product law and making the r additional output bits independent fair bits. Write
```
v = 2t²/(1+t²),
v0 = (a²+t²−2a²t²)/(1−a²t²),
W = W_(M,r)(v).
```
Then exactly
```
χ²(P || Q) = W + (v0−v) W'/M − 1.
```
At a degeneracy evaluate by continuity. Indeed a pair of means x,y has posterior mean (x+s y)/(1+sxy) for its first sign given product s. Its mean squared posterior mean is (x²+y²−2x²y²)/(1−x²y²). Conditional Parseval on the r fair comparison bits sums squares of the nonzero character biases. Independence of the T_i then replaces each ordinary selected site by v and site zero by v0. As the prefix monomial code is translation-invariant, the contribution from masks hitting zero is the ordinary weight derivative divided by M, after removing the one factor v. This proves the identity. In particular TV(P,Q)≤sqrt(χ²(P||Q))/2.

For example, with fixed nonzero homogeneous interior bias β, let t=β^L, a=β^(L−1) times the endpoint sign. At the paired-bank critical scale Mt⁴=O(1), **all extra read banks with r≤M/4 are asymptotically free in TV**. Their masks repeat at least four times; by inclusion in the full repeated code of dimension M/4,
```
χ² ≤ (1+v⁴)^(M/4)−1 + |v0−v| v³ (1+v⁴)^(M/4−1).
```
Here v=O(t²), v0=O_β(t²); the right side vanishes. Thus Euler's one-read extension becomes an extra M/4 reads; including the apex, every bank from M+1 through 5B/8+1 has the same pair-bank cutoff and critical TV curve. This says nothing yet about exact TV for larger extras, though the chi-square identity remains exact.

In this proof the named pair-product register plays the role of [a conditional report](https://github.com/eliottcassidy2000/math/blob/cf8e224c77d8822652688577e43978f81278b008/research/broadcast-three-read-nontree-sharp-parity-switch.md), the derivative is the same coordinate operation as a [marked denominator test](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd), and the independent sites activate a [tensor of exact local factors](https://github.com/eliottcassidy2000/math/blob/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7/research/moonshine-general-open-leg-smith-via-chunk-transport.md). This is an independent-residue benchmark, not a prime distribution theorem.
