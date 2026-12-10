# Short common Pollock centers at every odd modulus

For every ε>0 and every odd M, choose one positive integer center a=O_ε(M^(3/4+ε)), independent of the residue. Every residue modulo M is a sum of four positive tetrahedral numbers in two pairs around that same center, and one positive tetrahedral number of centered index O_ε(M^ε). In particular this also works at arbitrarily high odd prime powers. It uses a short interval of possible singleton indices rather than a bounded singleton palette. The [five-slot 2/3+ε result](pollock_five_short_box_oddsquarefree_two_thirds_20261210.md) has better size but assumes squarefreeness. Neither result implies integer equality with the target.

The key distinction is that an odd prime power can obstruct a nonunit sum of two squares at a bad valuation; force the circle target to be a unit first, without trying to tune a or grow a CRT progression of size M.

## Forcing a unit using only a short singleton interval

Write T(c)=(c³−c)/6. For any integer Z we need a c≥2 with gcd(Z−T(c),M)=1. If 3 divides M first choose a residue c₀ mod 9 such that T(c₀)≠Z mod 3: c₀=2 or 5 suffices, giving residues 1 or 2. (If 3∤M use the same form of progression with any c₀≥2.) Use c=c₀+9k and 0≤k<H. At each prime p≥5 dividing M at most three classes of k are forbidden, since the cubic coefficient and step 9 are units there. Let ρ_p≤3 be their number.

Inclusion–exclusion over these distinct primes is exact. The number of remaining k is

    H ∏_(p|M,p≥5)(1−ρ_p/p) + O(∏_(p|M,p≥5)(1+ρ_p)).

Indeed CRT gives ∏ρ_p residue classes for each selected squarefree divisor, each with counting error at most one. Both products can be bounded without knowing the factorization of Z: for every η>0 the first is ≫_η M^(−η), and the latter is ≪_η M^η. To see this, absorb the finitely many small primes into the constants and bound each remaining factor by the appropriate power of p. With H of order M^ε and η<ε/3, the count is positive for large M; bounded M can be absorbed into the constant, by CRT and nonempty allowed residues. This proves existence of c=O_ε(M^ε) uniformly in Z, even when some prime powers dividing M are very high. Only avoidance at the first digit was necessary.

## The unit circle Fourier estimate survives odd prime powers

For unit t mod p^j, p odd, write

    C_j(A,B)=Σ_(u²+v²=t mod p^j) e_(p^j)(Au+Bv).

At zero frequency the count is p^(j−1)(p−χ_p(−1)), by simple lifting of the smooth conic. If p^h exactly divides the frequency pair with h<j, reduce to depth j−h, multiplying the sum by p^h for the same smooth-lift reason. It therefore suffices to prove the primitive estimate |C_j(A,B)|≤2p^(j/2).

For j=1 this is the [prime circle Kloosterman calculation](pollock_short_fixed_centers_mod_prime_20261210.md). For j≥2, insert an additive multiplier λ for the circle equation. If λ is a nonunit, its summand vanishes: on the coordinate with unit frequency, shift the input by p^(j−1), leaving its quadratic phase unchanged but multiplying the linear phase by a nontrivial p-th root. For λ a unit, complete both squares. The product of quadratic Gauss factors is, after division by p^j, a unit of modulus one independent of λ, by the usual two-digit Gauss recurrence (the quadratic character in the odd-exponent case gets squared). The remaining sum is a Kloosterman sum

    Σ_(λ mod p^j, λ unit) e_(p^j)(−tλ−B₀/λ),
    B₀=(A²+B²)/4.

For the even modulus exponent j=2k, sum the last k digits first. The derivative equation tλ²=B₀ has at most two roots mod p^k, all simple when they exist. When j=2k+1≥3, summing the last k digits leaves the same roots mod p^k, with a quadratic Gauss sum in the remaining middle digit: its coefficient is a unit since t is a unit and B₀ must be a unit for a stationary root to exist. Thus the bound is 2p^(j/2) in both cases. This is the classical [odd prime-power stationary evaluation](https://pure.mpg.de/rest/items/item_3118941_1/component/file_3118943/content#page=13); here all nonunit inverse coefficients vanish in higher conductor automatically.

Combining by CRT now gives the same quantitative estimate as for squarefree moduli,

    |C_M(A,B)| ≤ 2^ω(M) √M √gcd(A,B,M),

and C_M(0,0)=M∏_(p|M)(1−χ_p(−1)/p). In particular, partially zero frequencies are charged their full p-adic depth, not just their mod-p support.

## Uniform short positivity and the common center

Apply the [triangular-weight divisor sublattice estimate](pollock_short_fixed_centers_squarefree_20261210.md) without change: it only uses that the positive divisors d|M contribute a summable d^(-3/2), and that the common zero frequency is removed before charging each sublattice. Explicitly the nonzero transform mass on multiples of d is O(min(M/d,M²/(Ld²))); with two coordinates the mass after deleting the common zero is U_d²+2LU_d. Hence the complete weighted error is O(2^ω(M)√M) for a radius window L, while the main term is

    (L²/M)∏_(p|M)(1−χ_p(−1)/p).

A sufficiently large L=O_ε(M^(3/4+ε)) makes it positive, using the elementary subpower bounds as in the squarefree note. For bounded M choose a full system of radii if necessary. This proves a short solution for every unit circle target over M.

Choose the pair center a to be a power of two exceeding the uniform radius bound by two, keeping a of the same order; it is a unit at all odd M. For target N put Z=N−4T(a) and choose the short c above. The normalized circle target (Z−T(c))/a is a unit, so it is attained by short radii. Then

    T(a−u)+T(a+u)+T(a−v)+T(a+v)+T(c) ≡ N mod M,

with all centered indices at least two. This proves the theorem.

## Direct replay and historical controls

The first check counts actual primitive-depth circle points by integer enumeration and checks the Fourier bound numerically for several frequencies. The second checks first-digit avoidance directly, not through the inclusion–exclusion formula.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
for(const [p,j] of [[3,2],[3,3],[3,4],[5,2],[5,3],[7,2]]){
  const q=p**j, chi=p%4===1?1:-1;
  for(const t of [1,2,q-1].filter(t=>t%p)){
    const pairs=[];
    for(let u=0;u<q;u++)for(let v=0;v<q;v++)if((u*u+v*v-t)%q===0)pairs.push([u,v]);
    if(pairs.length!==(q/p)*(p-chi))throw Error([p,j,t,"count"]);
    for(const [A,B] of [[1,0],[1,1],[p,1],[2,3],[p,p]]){
      let x=0,y=0;
      for(const [u,v] of pairs){const s=2*Math.PI*((A*u+B*v)%q)/q;x+=Math.cos(s);y+=Math.sin(s);}
      if(Math.hypot(x,y)>2*Math.sqrt(q*gcd(gcd(A,B),q))+1e-8)
        throw Error([p,j,t,A,B,"Fourier"]);
    }
  }
}
const T=c=>(c**3-c)/6;
for(const M of [27,45,175,243,525,675,2025]){
  for(let Z=0;Z<M;Z++)
    if(!Array.from({length:120},(_,i)=>i+2).some(c=>gcd(Z-T(c),M)===1))
      throw Error([M,Z,"no unit singleton"]);
}
~~~

- The [prime-power convolution/diagonal obstruction](../../01-canon/theorems/THM-2870-prime-power-convolution-versus-physical-diagonal-intertwiner-obstruction.md) warns against identifying Fourier behavior with a pointwise mask. Here actual smooth lifts supply the extra p^h at a nonprimitive frequency.
- The [log-free ramified Pisano tournament estimates](session110_overnight_20261030/LOGFREE_PRIME_TOURNAMENTS.md) separate uniform prime-power cancellation from a subsequent summation loss. Here the tent's exact transform mass likewise avoids an artificial interval logarithm.
- The [quadratic reversed-peel inclusion–exclusion ledger](../../01-canon/theorems/THM-2209-sharp-quadratic-reversed-peel-and-joint-fourier-ledger.md) retains exact signed overlap terms. Here keeping them across all distinct primes gives the short singleton without a full-size CRT search.
