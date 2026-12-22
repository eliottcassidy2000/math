# Growing count congruences can lock the checksum rounding phase

For fixed modulus h, [Cauchy's congruence law](https://github.com/eliottcassidy2000/math/blob/107c337a741e39ef2b62624427d962dd5b36b110/research/cauchy-gilbreath-1440-erasure-exact-joint-prefix-storage.md) keeps the universal Huffman surcharge. [Gauss's sparse-phase construction](https://github.com/eliottcassidy2000/math/blob/d858db5ef39bff6fad9847f9334852bd551943d1/research/gauss-gilbreath-1440-correlated-framing-rounding-spectrum.md) shows other correlated count laws can lock the phase. The phenomenon also occurs for an ordinary **binomial count conditioned on one growing modulus**, with an explicit limit law.

Let β=log₂(3/2) and 0<p<1. For m windows condition K~Bin(m,p) on one congruence class modulo an integer h=h_m with h→∞ and h=o(σ), σ=√(mp(1−p)). Choose b in that class closest to mp. Write βh=u+ε with u an integer and suppose (σ/h)ε→c is finite along a sequence. Write θ for any subsequential limit modulo one of
```
βb + log₂(σ/h) + (1/2)log₂(2π).
```
For the optimal nested checksum, the fractional binary self-information converges along that subsequence to
```
θ + cZ + Z²/(2 ln 2)  (mod 1),       Z~N(0,1).
```
This distribution is never uniform for finite c. Meanwhile, the entropy does keep the usual Gaussian term less log₂ h, with vanishing hidden count:
```
H(I) = m(1+pβ) + β(E[K]−mp)
     + log₂(σ/h) + (1/2)log₂(2πe) + o(1).
```
Here E[K] is under the conditioned law; keeping it exact avoids relying on a uniform bound for the bias in the mean when h grows.

## Proof

Stirling's formula on any fixed central band |k−mp|≤Cσ gives π_k=(h/σ)(2π)^(−1/2)e^(−(k−mp)²/(2σ²))(1+o(1)) for the conditioned prior. The normalizing mass is asymptotic to 1/h by summing on the mesh h/σ→0; standard binomial local Gaussian bounds control the tails uniformly (the distant linear-scale tail is exponential). In particular Z_m=(K−mp)/σ converges to N(0,1), and the same bounds in the entropy sum give H(K)=log₂(σ/h)+(1/2)log₂(2πe)+o(1).

Given K=k, the label is uniform on A_k=2^m(3/2)^k nested symbols. It lies in the top compatible band with probability at least 1−(2/3)^h. More generally the underestimate in units of h is bounded in tail by (2/3)^(hd) at distance d. Its entropy is o(1), so H(K|I)=o(1). On a fixed central band the label probability in the top band is π_k/A_k·(1+o(1)): all larger prior masses are at most a fixed multiple of π_k there and their rank denominators form a geometric progression with ratio (3/2)^h. Thus the self-information is
```
m + βk + log₂(σ/h) + (1/2)log₂(2π) + Z_m²/(2 ln 2) + o(1).
```
Subtract the integer u(k−b)/h. The remaining arithmetic phase contribution, apart from βb, is ε(k−b)/h=c Z_m+o(1) on the central band, since |b−mp|≤h/2. This proves the asserted phase law by truncating the central band and then letting C grow. Its nonzero integer Fourier coefficient at t=1 equals
```
e^(2πiθ) (1−2πi/ln 2)^(−1/2)
      · exp(−(2πc)²/[2(1−2πi/ln 2)]) ,
```
which is nonzero. The entropy formula follows independently from the chain rule H(I)=m+βE[K]+H(K)−H(K|I).

Take h along denominators of continued-fraction convergents to β, and take m=h³. Then σ/h grows like √h, while |ε|≤1/h, so c=0. The count entropy still grows like (1/2)log₂ h: growing count entropy alone does not force phase uniformity even within the family of binomial congruence conditionings. Determining the resulting binary Huffman rounding via the nonuniform phase law is a separate step; nonuniformity alone does not prove a particular different surcharge.
