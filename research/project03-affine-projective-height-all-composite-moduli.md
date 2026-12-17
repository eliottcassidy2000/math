# Exact affine probe height for every composite modulus

Let n be composite, p its least prime divisor, and B=n/p. The least coefficient height at which affine tangent marks can recover an arbitrary projective palette mod n is **B**. A projective class needs this full height **if and only if** one of its coordinates has additive order p modulo n. The number of hardest classes is **2p if p occurs to exponent one in n, and 2(p−1) otherwise**. This combines the [prime-power result](https://github.com/eliottcassidy2000/math/blob/2415f337eb1797e2b03f29ba7135fa6ce5734ae2/research/project03-affine-projective-marks-sharp-prime-power-height.md), [semiprime result](https://github.com/eliottcassidy2000/math/blob/ac247904c73375e61367e2facc4535799ed8f434/research/project03-affine-semiprime-sharp-height-and-extremal-axes.md), and [even and ternary results](https://github.com/eliottcassidy2000/absolute-shtuka/blob/843be8037bdfeca1b92383119cf57897d60ef32f/sources/project03-affine-mark-composite-height-even-and-ternary.md) with all remaining composite moduli.

As before, a primitive row reports membership of one point, and any nonprimitive row that includes that point also includes another point. Thus recovering arbitrary palettes is equivalent to representing every primitive projective direction within the height cutoff. A row and its annihilating point have the same height. A coordinate of additive order p is necessarily a nonzero multiple of B for every choice of primitive representative, which immediately supplies the lower bound and these candidate extremizers.

## A short lattice vector and a Jacobsthal completion

Let Λ be the integer lattice of pairs on the designated projective line modulo n, allowing scalar multiples by nonunits in the definition of the lattice. It is the kernel of a surjective determinant map to Z/nZ, hence has index n. Pigeonholing the integer square of side floor(sqrt(n)) gives a shortest vector w of sup norm λ≤sqrt(n). If w is primitive modulo n, its height is already <B except possibly for n=p², handled by the prime-power result. Otherwise λ≥p. Complete the shortest vector to an integer basis (w,z) of Λ; shortest implies it is primitive *in Λ*. Swap or reflect coordinates so w₁=λ and so the real line of z+t w has equation y=sx+c with 0≤s≤1 and c≥0. The determinant gives c=n/λ≤B.

For a prime ℓ|n on which w=0, z cannot also vanish, because Λ contains a primitive representative of the line. Such a prime does not constrain t. At each of the remaining r primes, exactly one residue of t makes z+t w nonprimitive. By CRT these exclusions are a translate of the nonunits modulo their squarefree product. [Kanold's Jacobsthal bound](https://eudml.org/doc/161543) gives a usable integer in every block of 2^r consecutive t (also for r=0). For a modern statement see [Calegari–Chen, Theorem 3.0.3](https://math.uchicago.edu/~fcale/papers/Fricke.pdf#page=23).

If s>0, all x in (−B,B−c) give |x|,|y|<B. If s=0 and c<B, that inclusion still holds. The corresponding open interval of t has length at least

    (2B−c)/λ = 2n/(pλ) − n/λ² ≥ 2sqrt(n)/p − 1,

where the expression decreases for λ≥p. Outside prime squares and distinct semiprimes, already handled, the last quantity is **strictly greater** than 2^r:
- r=0: n>p².
- r=1: at least two distinct prime divisors plus the non-semiprime condition give n/p²≥3.
- r≥2: there are at least r+1 distinct primes (at least one vanishes on w). With three, n/p² is bounded below by 15/2, 35/3, 77/5, or p≥7, according as p=2,3,5, or p≥7. These each give 2sqrt(n)/p>5. Every further distinct prime at least 5 multiplies this bound by more than two, proving 2sqrt(n)/p>2^r+1.

Hence there are enough consecutive integer choices strictly inside the square to avoid all excluded residues. The sole geometric exception is s=0,c=B. There the line has y=B and λ=p. A primitive vector exists within height B by the same sieve along x∈(−B,B), whose interval in t is even longer. Every vector on the projective line that is primitive has y of additive order p, since at least one representative does. This class attains the lower bound.

## Counting the hard directions

Write n=p^a n₀ with gcd(p,n₀)=1. For one coordinate to have additive order p, it must vanish in all factors of n₀, forcing the same axis there. In the p^a factor:
- for a≥2, that coordinate is a nonzero multiple of p^(a−1), and the other is a unit; there are p−1 local directions.
- for a=1, that coordinate is a unit and the other coordinate is unrestricted in its normalized chart; there are p local directions.

The two coordinate choices are disjoint for composite n. This yields the stated counts. This is a sharp arithmetic observation bound, not a classification of the actual Lean rotation.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function scan(m){
 const units=Array.from({length:m},(_,i)=>i).filter(i=>gcd(i,m)===1);
 const seen=new Uint8Array(m*m),peak=[];
 let H=0;
 function take(x,y,h){
  const u=(x+m)%m,v=(y+m)%m,k=u*m+v;
  if(seen[k]||gcd(gcd(u,v),m)>1)return;
  for(const c of units)seen[(c*u%m)*m+c*v%m]=1;
  if(h>H){H=h;peak.length=0;}if(h===H)peak.push([x,y]);
 }
 for(let h=0;h<=Math.floor(m/2);h++)for(let a=-h;a<=h;a++){
  take(h,a,h);take(a,h,h);
 }
 return {H,peak};
}
for(let m=4;m<=400;m++){
 let p=2;while(m%p)p++;
 if(p===m)continue;
 const B=m/p,{H,peak}=scan(m);
 if(H!==B||peak.length!==2*(B%p?p:p-1)||peak.some(([x,y])=>Math.abs(x)!==B&&Math.abs(y)!==B))throw Error("composite census "+m);
}
```
