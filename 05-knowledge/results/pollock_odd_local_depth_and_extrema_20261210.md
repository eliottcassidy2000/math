# Sharp local readout depths for both odd-arity Pollock problems

The four-tetrahedron density is maximized at zero by autocorrelation. The actual Pollock arities, five tetrahedra and seven octahedra, are odd. They have a different record rule: **at every prime p≥5 their exact local maximum and minimum are already visible at depth three. Zero need not maximize**, even after allowing all higher p-adic digits. For any fixed integer target, the exact normalized count stabilizes at a finite depth controlled by a single explicit integer built from its critical values.

This follows the project’s four-term critical-depth calculation and [zero-maximizer proof](https://github.com/eliottcassidy2000/math/commit/f2c488e8dc2b1821c1a31e9704f03aa3e8a5ba74), and was prompted by a separate [two-depth rational-character reconstruction](https://github.com/eliottcassidy2000/math/blob/e307c0d3f1f5e4e7b630a12608aa0e4c61c3b014/05-knowledge/results/fermat_absolute_shtuka_two_depth_rational_character_20261210.md). The analogy is the cutoff: a finite test suffices, but the cutoff for a given integer density below depends on its distance to a critical value. This is a local result only; it does not prove either additive conjecture.

## Statement and explicit finite algorithm

Use (s,F)=(5,(x³−x)/6) or (7,(2x³+x)/3). The first is the tetrahedral sequence with centered index, the second the octahedral sequence. For p≥5 put

    C_j(N)= #{x mod p^j : Σ_(i=1)^s F(x_i)=N mod p^j},
    σ_p(N)= lim_(j→∞) p^(-(s−1)j) C_j(N).

Let a be a first-digit target in F_p. If F' has no zero mod p, set B(a)=0, b_*(a)=0. Otherwise choose an exact root r∈Z_p of F'. The roots are ±r, both units, with simple derivatives. For h=−s,−s+2,...,s set K_h=hF(r) and b_h=binom(s,(s+h)/2). In the residue class a, consider all h with K_h≡a mod p; set B(a) to the sum of b_h over these h and b_*(a) to the largest b_h (zero if none). With m=(s−1)/2, the minimum and maximum **within this first digit** are

    L(a) = [C_1(a)−B(a)]/p^(s−1),
    U(a) = L(a)+b_*(a) p^(2−s)(1+p^(-m)).

These same extrema hold for the depth-three normalized count, not merely for the limit. Thus the global extrema are found by two finite optimizations over a; C_1 is the s-fold cyclic convolution of the one-slot histogram mod p. When a maximizing residue contains a critical box, any higher-digit maximizer follows a largest box to depth exactly two with a favorable third digit. No greater depth can improve it.

For the exact **value**, start with L(a), and for each h with d_h=v_p(N−K_h)≥2 add

    b_h p^(2−s) ρ_h((N−K_h)/p²),

where ρ_h is the normalized density of a diagonal unit quadratic form of rank s. If q=F''(r)/2, the determinant square class is the class of D_h=q^s (−1)^((s−h)/2), because F is odd. Its elementary recurrence is

    ρ_h(u) = 1+χ((-1)^m D_h u) p^(-m)               if p∤u,
           = 1−p^(1−s)                             if v_p(u)=1,
           = 1−p^(1−s)+p^(2−s) ρ_h(u/p²)           if p²|u,

with the geometric limit at u=0. Here χ is the quadratic character of F_p. For example, an integer target in the tetrahedral case needs no reading beyond

    1+v_p( product over h=1,3,5 of (243N²−h²) );

for the octahedral case replace the factors by 243N²+2h², h=1,3,5,7. These are nonzero integers. If no factor is divisible by p, the first digit already gives the exact limit, regardless of p. In particular, for fixed N there are only finitely many odd primes where lifting changes the normalized affine count.

## Proof

A nonsingular first-digit tuple gives exactly p^(s−1) lifts per step for every target continuation. The only other tuples have every coordinate among ±r. The initial set above each K_h consists of b_h first-digit boxes. On a box with signs e_i=±1 write x_i=e_i r+p y_i. Its contribution to the sum is exactly

    K_h + p² Σ_i e_i q y_i² (1+p γ_i y_i)

for units q and suitable γ_i∈Z_p, by direct cubic expansion around F'(e_i r)=0. For each coordinate y→y sqrt(1+p γ_i y) is a bijection at every depth: there is a unique square root≡1 mod p, and the difference of two transformed coordinates is their difference times a unit. For the latter assertion, write the difference using the difference of the two square roots, which equals p γ_i(y−y') divided by the sum of the square roots, a unit. Thus this is an exact measure-preserving change of variable, not a quadratic approximation. In particular there is no singular contribution for d_h=1. When it survives the p² condition, the normalized contribution is p^(2−s) times the quadratic density: the input box has mass p^(-s), and scaling the output by p² multiplies density by p².

For the quadratic count at a unit, finite-field orthogonality and the quadratic Gauss sum give p^(s−1)+χ((-1)^m D_h u)p^m solutions mod p; all are nonsingular. At zero mod p the count is p^(s−1), of which precisely one tuple is singular. Divide the all-zero tuple’s coordinates by p to obtain the recurrence. The same argument for finite counts, truncated at the requested digit, shows that if d_h is finite the box's count has stabilized by digit d_h+1. In fact a single matched branch that occurs at the maximal d_h changes between digits d_h and d_h+1: at the last step one changes an unconditioned quadratic count to the nonzero Gauss deviation for even d_h, or removes the all-zero quadratic tuple for odd d_h; for d_h=1 the box dies at depth two. The displayed integer bound follows from (N−K_h)(N−K_(−h))=N²−K_h² and v_p(N−K_(−h))≥0, with K_h²=h²/243 for tetrahedra and −2h²/243 for octahedra. For the latter use r²=−1/6 and F(r)=2r/9. This also explains why the norm polynomials, not just small-prime congruences, record the cutoff.

For the extrema, the quadratic maximum M=1+p^(-m) is attained at each favorable unit (χ((-1)^mD_h u)=1). Any zero first digit gives either just 1−p^(1−s) or at most 1−p^(1−s)+p^(2−s)M, strictly below M for m≥2. This upper bound follows by iterating the recurrence, using p^(2−s)<1. At depth one the finite quadratic count at zero is exactly 1, still below M. Also, distinct K_h in the same class mod p are distinct mod p²: their difference is (h−h')F(r) with F(r) a unit and 0<|h−h'|≤14<p². Therefore at most one critical center contributes for a given second digit. At most two center values share a first digit (the h range has at most eight consecutive values with step 2 and p≥5). Choose an unused second digit for the lower extremum, or one for a largest box and a favorable third digit for the upper extremum. This proves both assertions at depth three.

At 2 the five-tetrahedron densities are 31/32 and 35/32, depending on 4∣N, by the [dyadic mixture calculation](pollock_five_same_phase_20261210.md). Octahedral F is a permutation on Z_2, so its density at 2 is 1. At 3, either F on every fixed first-digit section is a permutation of Z_3 when parametrized by x=j+3y: the resulting polynomial in y has unit linear coefficient and higher coefficients divisible by 3. Hence both densities at 3 are 1.

## Exact counterexamples to the zero rule

* Tetrahedral arity five, p=19: there are no critical boxes. The maximum is 132981/19⁴ at N≡±1 mod 19, whereas σ_19(0)=131993/19⁴.
* Octahedral arity seven, p=5: the one-slot histogram is (1,2,0,0,2). The first-digit maxima are (391157,397285,389596,389596,397285)/5⁸. In particular the only maximizing first digits are ±1, and the exact optimal choice also needs the favorable third digit. This example includes multiple critical centers colliding modulo p, so it tests the second-digit separation.

Replay directly enumerates lifted one-slot histogram convolutions, independent of the quadratic argument. It also includes p=7 for the octahedral collision at h=±7.

~~~js
for(const [s,p,A,B,D,k,num,den,digits] of [
  [5,19,1,-1,6,2,132981n,130321n,"1,18"],
  [7,5,2,1,3,3,397285n,390625n,"1,4"],
  [7,7,2,1,3,3,1637978209841589n,1628413597910449n,"0"]
]){
  const q=p**k, mod=x=>(x%q+q)%q;
  const inv=Array.from({length:q},(_,i)=>i).find(i=>mod(i*D)===1);
  const hist=Array(q).fill(0n);
  for(let x=0;x<q;x++)hist[mod(mod(A*x**3+B*x)*inv)]++;
  let c=Array(q).fill(0n); c[0]=1n;
  for(let j=0;j<s;j++)
    c=c.map((_,i)=>c.reduce((v,x,r)=>v+x*hist[mod(i-r)],0n));
  const largest=c.reduce((a,b)=>a>b?a:b,0n);
  const residues=[...new Set(c.flatMap((x,i)=>x===largest?[i%p]:[]))]
    .sort((a,b)=>a-b).join(",");
  if(largest*den!==num*BigInt(q)**BigInt(s-1)||residues!==digits)
    throw Error([s,p,k,largest,residues].join(" "));
}
~~~

## Where this helps the proof search

Four-slot positivity from autocorrelation does not extend to the odd arities. Instead, any attempt to use a singular-box repair can explicitly identify viable depths from the small norm polynomials and optimize the local weights without searching unbounded p-adic lifts. The hard step is still arranging positive integer representatives for a specified target simultaneously with these local conditions. For the octahedral companion the [effective large-target theorem](https://doi.org/10.1112%2Fjlms%2Fjdv061) leaves a very large finite interval; a local maximizing class does not shorten it.

## Bounded singular-series records, in contrast to four terms

The [four-term primorial record law](https://github.com/eliottcassidy2000/math/commit/993edf20f2acab56097151b65f3205b95c422bc3) prompts a different conclusion here: for s=5 or 7, define the two **finite positive constants**

    U_s = product_p max_(u in Z_p) σ_p(u),
    L_s = product_p min_(u in Z_p) σ_p(u).

For any interval of positive integers of length H (location unrestricted), its largest singular series is U_s+O_s((log H)^(2−s/2)); its smallest is L_s+O_s((log H)^(2−s/2)). In particular, the odd Pollock arities have no growing record scale of the four-slot kind.

Indeed the prime-field Weil bound for the cubic gives |C_1(N)/p^(s−1)−1|≤2^s p^(1−s/2), uniformly in N, by additive orthogonality. Removing the singular first-digit tuples and then adding the quadratic contribution changes this by O_s(p^(2−s)). Hence all local factors are 1+O_s(p^(1−s/2)) uniformly at large primes, making the products absolutely convergent. For positivity at small p≥5, fix one noncritical coordinate; the other s−1≥4 cubic images have size at least ceil(p/3), and their sum is the entire field by Cauchy–Davenport. That gives a smooth tuple for every target and hence uniformly positive local minima at each such p. The explicit factors at 2 and 3 are positive as well.

Choose y=c log H with a sufficiently small absolute c and choose one maximizing (or minimizing) residue class mod p³ for each 5≤p≤y, and the appropriate residue at 2. By the depth-three theorem these are exact local extrema for every integer in the chosen classes. The Chinese remainder theorem gives one progression of modulus at most 4 exp(3Σ_(p≤y) log p), below H for sufficiently small c by Chebyshev’s bound; thus it hits every such interval. At larger primes the uniform log-product discrepancy is O_s(Σ_(n>y) n^(1−s/2))=O_s(y^(2−s/2)). The reverse bounds follow directly from the definitions. This quantifies attainable local-record weights without proving representability at any designated exceptional target.
