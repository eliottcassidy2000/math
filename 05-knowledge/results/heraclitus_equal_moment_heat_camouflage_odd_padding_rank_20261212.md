# Sparse heat camouflage after matching any finite list of moments

Let both signatures have one common repeated odd padding size G≥3 and fixed left-over signatures. Require equal moments
```
Σ_d b_d d^j = Σ_d b'_d d^j    (j=0,1,…,R),
```
so j=0 is block count, j=1 mass, and j=2 squared-size sum. Work in the original square-port model and take matched dyadic phases. The [count-and-mass result](https://github.com/eliottcassidy2000/math/commit/b61b9b9a18e08b67814cf5f41835f6b5fa290b1e) found G=9 for R=1. The next exact smallest sizes, for R=2,3,4,5,6, are respectively
```
15, 15, 21, 21, 33.
```
For G=15 and R=2, the smallest positive common residual mass is **405**. The corresponding pair can be written 72 size-five blocks and one size-45 block, versus 55 size-three blocks, five size-nine blocks and 13 size-15 blocks. Both have 73 residual blocks, mass 405 and squared-size sum 3825. The result concerns the single repeated padding model with fixed residuals, not arbitrary mixed padding schedules.

## Finite rank criterion for each fixed padding size

On the G-lattice a side block of size d has reduced conductor k=d/gcd(d,G), signed phase G/gcd(d,G) modulo k (apart from a common phase multiplier), and weight d. By the [reduced mark inverse](https://github.com/eliottcassidy2000/math/commit/af68c2974d9d6d606d8bf6a2755f08382087ff98), two residual signatures agree on that lattice exactly when for each **visible** reduced conductor/phase class the signed size-count differences Δ_d satisfy Σ d Δ_d=0. Sizes d>1 dividing G are invisible.

This gives a finite variable set even without bounding masses or individual block sizes. Write a real size as d=gk with g|G and gcd(k,G/g)=1. If a visible class contains two different candidates gk,g'k, then k divides (G/g)−(G/g') or (G/g)+(G/g'). These are nonzero on the difference side (and positive on the sum side), and have magnitude ≤2G. Thus only k≤2G can have any candidate difference. For each multiple-candidate visible class with sizes d₀,d₁,…, take the rational basis of its zero-weight differences given by one trade of d_i against d₀, with coefficients proportional to d₀ and −d_i. Keep one free coordinate for each invisible d|G,d>1. The R+1 moment equations on this basis are integer rows. A nontrivial rational kernel vector is equivalent, by clearing denominators and taking positive and negative parts, to two distinct residual signatures satisfying the requirements. Their lcms after padding coincide: lcm(G,d)=Gk and the positive visible k's in either residual side are the same.

Exact elimination gives these dimensions (columns are R=1,…,6):
```
G=3,5,7:  0 0 0 0 0 0
G=9,11,13:1 0 0 0 0 0
G=15:     3 2 1 0 0 0
G=17:     1 0 0 0 0 0
G=19:     2 1 0 0 0 0
G=21:     5 4 3 2 1 0
G=23:     1 0 0 0 0 0
G=25:     3 2 1 0 0 0
G=27:     5 4 3 2 1 0
G=29:     3 2 1 0 0 0
G=31:     2 1 0 0 0 0
G=33:     6 5 4 3 2 1
```

## An exact weight minimum at padding 15

For G=15 the only visible paired sizes are (7,105) and (9,45). Let a,b be the signed counts at 105 and 45; the counts at 7 and 9 must be −15a and −5b. The remaining sizes are invisible 3,5,15. Matching count, mass and squared-size sum solves their signed coefficients as
```
Δ₃=−385a−55b,   Δ₅=483a+72b,   Δ₁₅=−84a−13b.
```
Half the weighted absolute sum is the positive residual mass (any common residual block could only raise it). For a=0 this is 405|b|, attaining 405 at |b|=1. For a≠0 put x=b/a. Twice the mass divided by |a| is
```
3|385+55x|+5|483+72x|+15|84+13x|+210+90|x|.
```
As a weighted sum of absolute distances this is minimized at a weighted median x=−161/24: the breakpoint weights in order are 165,360,195,90. Its minimum is 910. Thus a nonzero a costs at least 455, and 405 is the exact smallest residual mass. Matching the cubic moment is still possible at G=15, but imposes the additional relation 3829a+213b=0.

## All finite moment lists can be hidden

For a simpler general construction choose any odd G with at least R+2 nonsingleton divisors. Choose that many distinct sizes dividing G and take a nonzero integer kernel of their R+1 moment rows (the rank is R+1 by Vandermonde). The signed coefficients split into two residuals with matching moments. They are all invisible after passing to the G-lattice. For example choosing a product of enough distinct odd primes supplies exponentially many divisors in the number of primes used. So no fixed finite list of ordinary power moments excludes these near-aliases.

Let T be the number of common padded sites, divisible by G. Since the residuals agree on the G-lattice, all differing Fourier modes are damped by the common factor at most β_G^T, where β_G=(2+cos(2π/G))/3<1. As in the [finite quotient sampling argument](https://github.com/eliottcassidy2000/math/commit/b61b9b9a18e08b67814cf5f41835f6b5fa290b1e), this yields TV O(β_G^T) uniformly over positive heat times, even approaching zero. On the finite torus before smoothing, each shared positive quotient class converges to its uniform lift; squared differences over those positive cells give chi-square O(β_G^(2T)), and zero quotient cells contribute neither law. At any fixed time, the Fourier mode (1,0) has a nonzero residual difference by the [exact first-shell inverse without a growing filter](https://github.com/eliottcassidy2000/math/commit/af68c2974d9d6d606d8bf6a2755f08382087ff98), and padding damps that mode by exactly β_G^T. Thus the exponential rate is attained, not merely bounded above. Distinguishing two specified residuals by independent heat samples takes Θ(β_G^(−2T)) samples at fixed time; the lower estimate also allows adaptively chosen times by the KL chain rule.

## Exact rank replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):a
const gZ=(a,b)=>b?gZ(b,a%b):a<0n?-a:a
function bases(G){
 const groups=new Map(),tr=[]
 for(let g=1;g<=G;g++)if(G%g===0){
  if(g>1)tr.push([[g,1n]])
  for(let k=3;k<=2*G;k+=2){
   const u=G/g;if(gcd(k,u)>1)continue
   const v=u%k,key=[k,Math.min(v,k-v)].join(":")
   const z=groups.get(key)||[];z.push(k*g);groups.set(key,z)
  }
 }
 for(const z of groups.values())for(let i=1;i<z.length;i++){
  const h=gcd(z[0],z[i])
  tr.push([[z[0],-BigInt(z[i]/h)],[z[i],BigInt(z[0]/h)]])
 }
 return tr
}
function rank(A){
 let row=0
 for(let j=0;j<A[0].length&&row<A.length;j++){
  const p=A.findIndex((u,i)=>i>=row&&u[j]!==0n)
  if(p<0)continue
  ;[A[p],A[row]]=[A[row],A[p]]
  for(let i=row+1;i<A.length;i++)if(A[i][j]){
   const a=A[row][j],b=A[i][j]
   for(let k=j;k<A[0].length;k++)A[i][k]=a*A[i][k]-b*A[row][k]
   const h=A[i].reduce(gZ,0n)
   if(h>1n)A[i]=A[i].map(t=>t/h)
  }
  row++
 }
 return row
}
const min=Array(6).fill(null)
for(let G=3;G<=33;G+=2){
 const C=bases(G),ds=[]
 for(let R=1;R<=6;R++){
  const A=Array.from({length:R+1},(_,j)=>C.map(v=>v.reduce((z,[d,b])=>z+b*BigInt(d)**BigInt(j),0n)))
  const d=C.length-rank(A);ds.push(d)
  if(d&&min[R-1]===null)min[R-1]=G
 }
 console.log(G,ds)
}
if(String(min)!=="9,15,15,21,21,33")throw Error(String(min))
```
