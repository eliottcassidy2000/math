# A fixed-height Erdős–Straus atlas covers almost all primes

The [primitive-port graph](erdos_straus_primitive_port_geometry_20261213.md) has two readings. Here keep only Type II and set its canonical ray height t=1. For any fixed c<3/8, all but O_c(X exp(-c (log log X)^2)) primes p≤X admit a primitive witness of this restricted form. The exceptions may still be infinite. This statement concerns the fixed-height family, not the best known estimate for unrestricted Erdős–Straus.

## One certified edge of the atlas

For a small positive u and an odd prime p>u, try prime divisors q of p+4u². Require q=-p mod 4u and require v=(p+q)/(4u) to be coprime to u. Since q is coprime to 4u, the divisor condition is exactly q|u+v. Take w=q, h=(u+v)/q, so that p=4uv-w and the three denominators are (uv,phu,phv). Positivity and the unit-fraction equation follow immediately. Coprimality of u,v makes t=1 a primitive, not just an unnormalized, height.

## Uniform counting proof

All logs are natural except log₂. Fix δ∈(0,1) and ε∈(0,1). Put U=floor((log X)^δ), and
M=lcm_{u≤U}(4u rad(u)), which divides 4 lcm(1,…,U)^2. In particular M=exp(O(U))=X^o(1). Split p into reduced classes a mod M. For each u, the allowed q occupy exactly φ(rad(u)) residue classes modulo m_u=4u rad(u), namely q=-a+4u k with k a unit modulo rad(u). Each class is reduced because every prime dividing m_u already divides 4u. Their fraction among primes is
     
    ρ_u=φ(rad(u))/φ(4u rad(u))=φ(u)/(u φ(4u))
       =1/(2u) for u odd and 1/(4u) for u even.

An exceptional prime p class a must avoid p=-4u² mod q for every q in those classes. To sieve for primality too, include the forbidden residue p=0 mod q. Work only with primes y<q≤z, where y=exp(U^ε) and z is chosen below. For large X, q>4U², making all the residues for a given q distinct. Define ν(q) to be the number forbidden, namely 1 plus the number of qualifying u; then 1≤ν(q)≤U+1. Write g(q)=ν(q)/q and

    κ=1+Σ_{u≤U}ρ_u
     =1+(1/2)H_U-(1/8)H_floor(U/2)
     =(3/8)log U+O(1).

By [Siegel–Walfisz in the theta form](https://dms.umontreal.ca/~andrew/CurrentEventsArticle.pdf#page=15), followed by partial summation, uniformly in a,
    
    Σ_{y<q≤z} g(q) = κ(log log z-log log y)+O(1),
    Σ_{y<q≤z} g(q) log q = κ(log z-log y)+O(1).

Indeed m_u≤4U² is bounded by a fixed power of log y, and summing even over O(U³) allowed classes is harmless by choosing the logarithmic saving in that theorem sufficiently large depending only on ε. Both formulas use only q in the specified interval. Also Σ g(q)²=O(U²/y).

Set K=log₂(3(U+1)), R=X^(1/(20K)), and z=R^(1/(4κ)). In a fixed progression p=a mod M, the number of integers in [1,X] satisfying all the forbidden conditions for q|d is (X/M)g(d)+O(ν(d)). Here d is squarefree and consists of primes in (y,z]; this follows from CRT and each such prime is coprime to M. Apply [Selberg's upper bound sieve](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/#more-8144), specifically Theorem 30, with sieve level R². The error is at most
     
    Σ_{d≤R²} τ₃(d) ν(d) ≤ Σ_{d≤R²} d^K ≤ O(X^(1/5)),

since (3(U+1))^ω(d)≤d^K. Summing over all a keeps this O(X^(1/5+o(1))).

The main-term denominator is J=Σ_{d≤R} ∏_{q|d}g(q)/(1−g(q)). Normalize the complete Euler product to a probability distribution, by selecting each q independently with probability g(q). For the selected squarefree product d, the second harmonic estimate gives E(log d)≤(log R)/4+O(1). Markov's inequality yields J≥(1/2)∏(1−g(q))^(−1) for all sufficiently large X. Hence summing the main terms over a bounds their total by
     
    O(X exp(-κ(log log z-log log y))).

Primes ≤z can be discarded separately in O(z), which is negligible on the displayed scale. Finally log log z=log log X-O(log log log X) and log log y=εδ log log X+o(1). Therefore the available exponent coefficient is (3/8)δ(1−εδ)+o(1). Fixing δ close enough to 1 and then ε small proves the claimed bound for every c<3/8.

## Structural implication and replay

The fixed-height chart uses one shift p+4u² and a coprime residue port; it is almost universal despite the separate logarithmic obstruction to bounding the lattice site uv and the port w. Controlling a bounded list of sites and controlling the ray-height coordinate are genuinely different problems.

The [replay](erdos_straus_fixed_height_atlas_replay_20261213.cjs) checks that among the 9,588 primes 8<p≤100,000, the first u ports u≤1,2,…,8 give coverage counts 6,872; 7,514; 8,026; 8,140; 8,345; 8,431; 8,540; 8,593. Each emitted primitive witness passes a BigInt reciprocal identity. The sieve theorem is independent of these finite counts. The prime-divisor-only scan already misses p=13 at every u≤8; that does not rule out composite ports or other charts.
