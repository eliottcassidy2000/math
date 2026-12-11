# At two, the sign separates norm delay from coherent rank

2026-12-11 · Fermat S350. Dyadic nonlinear principal-unit test sector. The preceding [odd-prime theorem](fermat_sparse_cyclotomic_clock_delayed_norm_stabilization_20261211.md) links norm delay and rank to one clock. At two they can be moved independently by changing the sign.

Let b∈Z_2^×, b≠±1. Set h=v₂(b−1), choose ε∈{0,1} with a=(−1)^ε b∈1+4Z₂, and put s=v₂(a−1)≥2 and d=2^(s−2). On U_n=O_{Q₂(ζ_{2^n})}^× (all units are principal) define F=σ_b−b, i.e. x↦σ_b(x)x^(−b), and C_n=U_n/FU_n.

**Result.** At each n≥2, the norm from level n+k has image of index 2^min(k,h), and its stable image D_n is first reached at k=h. The inverse limit of C_n under norm is torsion-free of rank 2d+1=2^(s−1)+1 over Z₂; one coordinate is canonically the norm-coherent roots of unity. At n=1 the norm image instead stabilizes to zero after h+1 steps. In particular b=9 and b=−9 both have rank five, but their norm delays at all n≥2 are three and one. This is an integral result, not obtained by dividing by two and making rational sign projections.

## The norm delay

For n≥2 put A_n=N_{K_n/Q₂}, with image 1+2^n Z₂ on units. By cyclotomic local reciprocity a unit of K_n is a norm from K_m precisely when its absolute norm lies in 1+2^m Z₂. The same holds for n=1 with A₁ the identity and A₁(U₁)=Z₂^×. Total ramification permits the criterion to be stated on units: any field-element preimage has the same normalized valuation as its norm.

The relation A_n(Fx)=A_n(x)^(1−b) shows A_n(FU_n)=1+2^(n+h)Z₂ for n≥2. Thus D_n is the kernel of the induced absolute norm to (1+2^n Z₂)/(1+2^(n+h)Z₂), and the image from n+k has the stated index. At n=1, (Z₂^×)^(1−b)=1+2^(h+2)Z₂: the sign is killed and exponentiation on 1+4Z₂ shifts filtration by h. The quotient C₁ is Z/2⊕Z/2^h. For m≥2 the norm image is the image of 1+2^m Z₂ in that quotient, giving index 2^min(m−1,h+1). For n≥2, D_n is also V_n/FV_n with V_n=ker A_n, since the power 1−b is injective on 1+2^n Z₂.

There is a direct check on every finite order. Let L=ord_{2^n}(b) and w=v₂(b^L−1). Then

    log₂ |C_n| = n + (2^(n−1)/L) w,
    log₂ |D_n| = n + (2^(n−1)/L) w − h  (n≥2).

Indeed the logarithm image is a full lattice in K_n with kernel μ_{2^n}. On that lattice the determinant is a product of 2^(n−1)/L copies of ±(b^L−1), by the rational normal basis theorem. F kills the roots directly and its logarithmic map is injective, so the root subgroup injects into C_n. For n>s, L=2^(n−s) when ε=0 and also when ε=1, since the sign has order two and the principal order is then already even. In this range w=n, so log₂|D_n|=(2d+1)n−h. This growth by itself does not prove the torsion-free limit.

## The integral limit without sign idempotents

Let G=⟨δ⟩×⟨y⟩ with δ=σ_{−1}, y=σ_{a₀} and a₀^d=a in 1+4Z₂, found by dividing log(a) by d. Write R=Z₂[[G]], T=y−1 and A=Z₂[δ]/(δ²−1), so R=A[[T]]. The operator F is δ^ε y^d−b. Up to multiplication by δ^ε it is the monic polynomial (1+T)^d−δ^ε b. This is distinguished over the complete local ring A: the intermediate binomial coefficients are even (d is a power of two) and the constant is zero modulo the maximal ideal (2,δ−1). By Weierstrass division F is injective on R and R/FR is free of rank d over A, hence free of rank 2d over Z₂.

For the 2-adic Coleman exact sequence use [Tsuji, Theorem 4.1](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.1284.pdf#page=12), specialized to the base field Q. With U∞ the unit norm limit and W=Z₂(1), it gives

    0 → W → U∞ → R → W → 0.

The right-hand map evaluates at the cyclotomic character. In writing W as the unit norm kernel, choose the sign-adjusted coherent generators −ζ_{2^n} for n≥2: N ζ_{2^(n+1)}=−ζ_{2^n}, while N(−1)=1. At level 1 the compatible root is 1. Let I=ker(R→W). F annihilates W and is injective on I (it is already injective on R). The snake lemma on 0→I→R→W→0 gives
    
    0 → W → I/FI → R/FR → W → 0.

The kernel of the surjection R/FR→W is free over Z₂ of rank 2d−1, so I/FI is free of rank 2d, by extension by a free rank-one module. A second application to 0→W→U∞→I→0 gives
    
    0 → W → U∞/FU∞ → I/FI → 0,

which splits as Z₂-modules and proves torsion-freeness and rank 2d+1. No G-equivariant splitting is asserted. Exactness of inverse limits for compact groups identifies U∞/FU∞ with lim C_n: for coherent classes, choose representatives at each finite top level and project down, then use the finite intersection property. Apply the same argument to coherent elements of the subgroups FU_n to obtain a coherent preimage under F.

For sample b=9 and b=−9, at all n≥4 the stable groups have orders 2^(5n−3) and 2^(5n−1), respectively. Thus the extra sign changes the finite defect and time to stabilization, not the free rank. This also explains why the first shallow norm layer cannot be inferred from the infinite rank. No classification of finite dyadic invariant factors or claim about the analytic absolute-shtuka chart is made here.
