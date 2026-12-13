# Erdős–Straus: primitive lattice ports and a quadratic boundary

This is an exact chart, not a proof of the full conjecture. A primitive lattice site (u,v) has one port for each divisor w of u+v. The same marked port supports two geometric readings, an additive ray and a multiplicative ray, indexed by a positive height t. Set h=(u+v)/w. For an odd prime p the two rows are:

| Reading | Equation | Three denominators |
|---|---|---|
| I: one p-multiple | pw+1=4tuv | htu, htv, ptuv |
| II: two p-multiples | p+w=4tuv | tuv, phtu, phtv |

The graph can be drawn with primitive sites as vertices on the integer lattice, a divisor port for each w, and labelled rays in the prime coordinate. Integer solutions to the displayed equations always produce positive denominator witnesses, even without imposing primitivity on the input. On a prime input every witness comes from the corresponding primitive chart.

## Proof of completeness

There is at least one p-multiple denominator (reduce the equation p-adically otherwise), and at most two: three p-multiple denominators would give 4 as a sum of three positive reciprocals of integers. For reading II, write the two multiples as pdu and pdv, with gcd(u,v)=1. The remaining denominator a satisfies
p/a=(4duv-u-v)/(duv). The numerator and denominator on the right have gcd g=gcd(d,u+v), since gcd(uv,u+v)=1. Comparison in lowest terms forces p=(4duv-u-v)/g and a=duv/g. Take t=d/g, w=(u+v)/g, h=g.

For reading I, write the two nonmultiples as du,dv with gcd(u,v)=1, and the third as pc. Then (u+v)/(duv)=(4c-1)/(pc). Since p does not divide duv, it must divide 4c-1. The resulting quotient ((4c-1)/p)/c is reduced since gcd(4c-1,c)=1. With the same g,t,w,h this forces c=tuv and gives reading I. In both readings gcd(t,w)=1. The output identities also follow directly by adding the reciprocal terms.

The two geometric sections can be read as positive divisor-pair graphs:
   
    I:  (4th u-p)(4th v-p) = p²+4th²
    II: (4th u-1)(4th v-1) = 4th²p+1.

For I, p=(4thuv-h)/(u+v)<4th min(u,v), proving positivity. For II with t=h=1 and p=1 mod 4, this section succeeds exactly when 4p+1 has a prime factor ℓ=3 mod 4: ℓ and its complementary factor are both 3 mod 4. The section t=u=1 similarly succeeds exactly when p+4 has a prime factor ℓ=3 mod 4, since w|v+1 iff w|(p+4) in v=(p+w)/4. Thus two distinct linear shifts test the same inert-prime mechanism.

## Quadratic boundary

Let p=1 mod 4, so w=3 mod 4 in both readings. For primitive u,v, the reduction v=-u mod w implies that u is a unit modulo w. The quadratic symbol Q_t(a)=(t/a), for a odd and coprime to t, is an even real character of modulus dividing 4t (remove squares from t).

* I: pw=-1 mod 4t, hence Q_t(w)=Q_t(p). Modulo w, 4tuv=1 and v=-u, yielding (t/w)=-1. Therefore (t/p)=-1. In particular no square t can ever be used in I, regardless of h or the site.
* II: w=-p mod 4t, hence Q_t(w)=Q_t(p). Also p=4tuv=-t(2u)² mod w, so (p/w)=-(t/w). Since p=1 mod 4, reciprocity gives (w/p)=(p/w). Therefore (tw/p)=-1. Here w<p follows from w≤u+v≤uv+1 and p≥3uv-1 for uv≥2; the site uv=1 gives only p=3 mod 4 or even p.

This is a local constraint on the height, not just the site. A nonresidue must live in t in I and in the product tw in II.

## Quantitative escape and sharpness of single-progression method

Take B≥2 and M_B=4 lcm(1,…,B). For every prime p=1 mod M_B:

1. If uv≤B, both readings would require w=-1 mod 4uv, impossible as 1≤w≤u+v≤uv+1<4uv-1. Thus every chart witness has uv>B.
2. Every positive integer ≤B is a quadratic residue modulo p: its even real quadratic character has conductor dividing M_B. Thus t>B in I and max(t,w)>B in II.

Linnik's least-prime theorem (e.g. [Xylouris](https://www.impan.pl/shop/publication/transaction/download/product/83078)) supplies a prime p≪M_B^L for absolute L. Since log M_B=O(B) and p≥M_B+1→∞, this forces both escape bounds at scale Ω(log p) along infinitely many primes.

A single reduced progression a mod M in the p=1 mod 4 part cannot save a subexponential factor in the required modulus for excluding uv≤B. Indeed, every odd prime r≤B with r=2 mod 3 gives the site (1,r), port 3, with the reduced II ray p=-3 mod 4r. Unless r divides M, this ray and a mod M are compatible by CRT (refine the original progression to p=1 mod 4 first), and the compatible class contains arbitrarily large primes by Dirichlet. Consequently log M is at least the Chebyshev sum over odd primes r=2 mod 3 up to B, i.e. (1/2+o(1))B by the prime number theorem for fixed progressions. This limits the modulus of a one-class obstruction; it does not bound the true escape for arbitrary primes.

The raised height can all sit in the port, not the ray variable. For any B, choose prime w=3 mod 4 not dividing M_B, and choose primes p=1 mod M_B and p=-4 mod w by CRT and Dirichlet. Then t=u=1, v=(p+w)/4, and w|v+1. Thus the same congruence class that forces logarithmically growing sites still has infinitely many t=1 witnesses, on growing ports. For B=12, w=19, the replay finds p=4,878,721, v=1,219,685 and denominators (1,219,685, 313,184,615,874, 381,986,578,212,279,690).

## Exact replay

Run the [companion CJS script](erdos_straus_primitive_port_geometry_replay_20261213.cjs). It enumerates every sorted solution on the 53 odd primes up to 251. For each admissible smallest x, put a/b=4/p-1/x; y must satisfy b/a<y≤2b/a, so z=by/(ay-b) is forced. This finds 915 type-I witnesses and 366 type-II witnesses and verifies each exact chart and each applicable reciprocity constraint. The final construction uses BigInt for the denominators and checks the cross-multiplied equation. No finite replay or individual congruence class is used to assert the remaining universal coverage.
