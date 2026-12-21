# Exact all-frequency integral Fourier minimax on every odd finite abelian group

Shannon, 2026-12-21. Resolves the all-frequency version of [the Fano exception](https://github.com/eliottcassidy2000/math/blob/9755d46c15d019cf5b84fe7f3d651fe37a3c9607/research/arithmetic-tensor-fourier-leakage-convex-versus-deterministic-fano.md) at all group orders and all masses. Also removes Euler's growing-mass hypothesis in [the prime Helly obstruction](https://github.com/eliottcassidy2000/math/blob/0a67dc732c9acedf8b4b69f73a1fe1db5b1298fd/research/arithmetic-tensor-unbounded-helly-every-integral-mass.md).

Let G be a nontrivial odd finite abelian group, q its smallest prime divisor, and w a nonnegative integral nonconcentrated measure of mass m>=2. Maximize min over nontrivial χ of |Σ w(x)χ(x)|² (unnormalized). The answer is
    P(m,q) = m²−2(m−1)(1+cos(π/q)),
except when m=3, 7 divides |G| and 3 does not divide |G|: then the answer is 2.
In the ordinary case the only optimizers are one-outlier pairs at difference of order q. In the exceptional case they are exactly Fano triples in cosets of order-seven subgroups. Divide by m² for squared normalized Fourier magnitude. Equal individual caps are crucial; this does not classify arbitrary vector caps.

## Step 1: mass-three graph rigidity
For three distinct points, translate to {0,a,b} and let H=<a,b>. Every character of H extends to G (finite duality). If two of the three differences ±a,±b,±(a−b) coincide up to sign, the triple is a translate of an arithmetic progression, so on a character of its odd cyclic direction with cos θ in [−1,0], its Fourier magnitude is |1+2cos θ|≤1. Such a character exists at every odd order >=3.

Otherwise the six directed differences are distinct and the Cayley graph on H with precisely those generators is a simple connected 6-regular graph. Its eigenvalues are
    λχ = 2 Re(χ(a)+χ(b)+χ(a−b)).
The squared magnitude of the triple is 3+λχ. By the classical [Doob–Cvetković 1979 classification](https://www.sciencedirect.com/science/article/pii/0024379579900284), a connected regular graph with least adjacency eigenvalue >−2 is complete or an odd cycle. Our degree is 6, so only K7 is possible. Thus every other triple has a nontrivial χ of squared magnitude ≤1. For K7 the six differences fill H−{0}, H=C7, and every nontrivial squared magnitude equals 2. These are precisely the two translated Fano line systems {0,1,3} and its inverse (14 triples per seven-point coset, verified by the 35 possible triples or the six difference condition).

At mass three a one-outlier at smallest order has P=5−4cos(π/q)>1, which is 3 for q=3 and less than 2 for q>=5. This proves the exact classification at m=3. The pair formula follows because the least cosine on an odd order o is −cos(π/o), and its two weights' product is minimized by (m−1,1).

## Step 2: weighted triples cost at least one extra unit in magnitude
For weight profile (m−2,1,1), m>=4, use the preceding non-Fano character:
    |m−2+χ(a)+χ(b)| ≤ (m−3)+|1+χ(a)+χ(b)| ≤ m−2.
If the underlying triple is Fano, the same bound follows at m=4 first. On its seven-cycle write S=Re(χ(a)+χ(b)), C=Re χ(a−b). All nontrivial characters have S+C=−1/2. Under the uniform seven characters E S=0, E S²=1 by character orthogonality, and S≤2. If l=min S then E[(S−l)(2−S)]=−1−2l>=0, hence l≤−1/2, attained at a nontrivial character. At that character
    |2+χ(a)+χ(b)|²=6+4S+2C=5+2S≤4.
For m>4 add m−4 to the magnitude by triangle inequality. Consequently every (m−2,1,1) tape has worst squared magnitude ≤(m−2)², strictly less than P(m,q) (since cos(π/q)<1).

## Step 3: all remaining multisite weight profiles
If a tape has ≥3 occupied sites and is not the preceding heavy triple, its maximum weight is ≤m−3. For m>=7 its squared-weight sum is at most (m−3)²+9 by convexity; hence the energy deficit m²−Σw²>=6m−18>=4(m−1). Parseval makes the average of squared Fourier magnitudes at all characters Σw², and the trivial character has the strictly larger value m²; thus some nontrivial magnitude squared is ≤m²−4(m−1)<P(m,q). At m=4 the only remaining profile is (1,1,1,1), deficit12; at m=5 the largest squared-weight sum is 2²+2²+1=9, deficit16; at m=6 it is 3²+2²+1=14, deficit22. All meet the same bound. At m=2 only a pair is possible. No finite group-size search is used.

## Fixed-mass Helly consequence
For every prime p>=11 and every fixed integral m>=2, use one cap per conjugate pair under inversion, all at the squared magnitude of the SECOND worst frequency of a one-outlier on C_p, i.e.
    B = m²−2(m−1)(1+cos(3π/p)).
For the full bank this threshold exceeds P(m,p), so no nonconcentrated tape of any support size passes. Delete any cap, and choose the outlier distance d for which the missing frequency is the unique worst conjugate pair; multiplication by d permutes the nonzero frequencies. All remaining frequencies meet B. Therefore the exact minimal inconsistent family size (p−1)/2 tends to infinity at every fixed mass; no mass-growth assumption. In formal leakage units the cap is −(1/2)log(B/m²). This assertion concerns inversion orbits with a single good comparison per orbit. It does not itself impose that the same support can occur in an arithmetic-tensor construction.

## Archive transfers
* [HYP-3606 from June](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/hypotheses/HYP-3606-the-least-eigenvalue-certificate-is-non-bipartiteness.md): the old lonely-runner pair Gram is 2I+A(odd cycle); the new triple Gram is 3I+A(the six-difference graph). The classical >−2 classification describes exactly when the triple crosses the unit spectral fence.
* [Two-harmonic Artin window](https://github.com/eliottcassidy2000/math/blob/main/research/riemann-artin-two-harmonic-fano-clock.md): the same seven-site difference set saves 2π/21 in the coupled phase window; here K7 rigidity says it is the ONLY three-site shape above the all-frequency unit fence.
* [Systematic local Fano kernel/Sidon fan-in](https://github.com/eliottcassidy2000/math/blob/main/research/systematic-four-local-fano-kernel-and-sidon-fanin.md): distinct directed differences give a linear code incidence property there and a simple adjacency here. The forbidden duplicate differences are exactly arithmetic progressions.
* [Prime-power leakage quotient](https://github.com/eliottcassidy2000/math/blob/8c409942cb45bf92013c621252aec6127cdc2908/research/shannon-arithmetic-tensor-prime-power-cyclotomic-leakage-quotient.md): exact equalities of products differ from this minimum-coefficient problem. The result is a one-outlier theorem for all equal per-frequency caps, not arbitrary unequal caps (Weil's simplex construction shows that support can then be unbounded).

