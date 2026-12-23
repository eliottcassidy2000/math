# Explicit narrower spectral band for the three-box Andrica certificate

The [three-box proof](https://github.com/eliottcassidy2000/math/commit/badf1d0a94aeb11952c07f4a90ec6760f444ed25) used an all-height bound. The following finite band suffices while keeping its certified constant 0.11.

Assume RH. For each prime p≥2^64 put Y=p+√p, L=log Y, a=log(1+1/√p), A=√Y/(50L), B=40√(YL). It is sufficient to assume

|S_Y(T)|≤0.11T for A≤T≤B, where S_Y(T)=Σ_{0<γ≤T}Y^(iγ).

No cancellation assumption outside the band. Under this extra unproved hypothesis all Andrica holds, using [Visser's verified prefix](https://arxiv.org/abs/1812.02762).

Proof. Use the same positive physical kernel of three boxes, and F(t)=sinc³t. Normalize the explicit formula by √Y. The variation bound V<1.491, and a√Y≥(1+p^−1/2)^−1/2, give cost from the middle partial-summation integral at most 0.66 V/(a√Y)<0.9841. The boundary terms at A,B cost at most 0.22/(50L)+0.22·27/[(a√Y)^3·1600L]<0.00019 because |F(u)|≤min(1,|u|^−3).

For both omitted tails use the unconditional zero count N(t)≤t log(t)/5 for t≥1000, an immediate weaker bound from [Hasanalizade–Shen–Wong, Corollary 1.2](https://arxiv.org/abs/2107.06506) (their remainder is <0.104 log t+0.258 loglog t+9.368). A≥10^6 at the cutoff and increases. Low tail cost ≤2N(A)/√Y≤0.4 log A/(50L)≤0.004. High tail bound:
Σ_{γ>B}γ^−3 ≤ 3/5 ∫_B^∞ log t/t³ dt = (3/5)B^−2[(log B)/2+1/4].
Thus the normalized high cost, including both signs, is ≤32.4[(log B)/2+1/4]/[(a√Y)^3·1600L] <0.00646. The last numerical inequality follows since log B/L =1/2+(log40+(log L)/2)/L is decreasing for L≥64 log2, as is 1/L, while (a√Y)^−3 ≤(1+2^−32)^1.5. Add the prior conservative prime-power and trivial-zero cost <0.002. Total <0.99675, whereas the normalized positive main term is ≥1. This proves existence of a prime strictly inside (p,(√p+1)²). These constants were bounded by elementary arithmetic at the cutoff, not sampled asymptotics.

The band has ratio B/A=2000 L^1.5 and the upper endpoint scales as √(Y log Y), rather than √Y log²Y. The earlier four-box finite-band argument is structurally related but uses a different cancellation coefficient and window. This is a literal loss-elimination by compact smoothing plus explicit omitted-band charges. It does not prove the required spectral bound.

Archive connections: prior dyadic/tournament named Fourier bank, MRB truncated-tail integral, Gilbreath boundary-versus-window seam.
