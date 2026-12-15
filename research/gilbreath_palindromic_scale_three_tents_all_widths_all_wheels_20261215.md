# Scale-three palindromic sharp tents are admissible at every width and every wheel

The [width-173 literal witness](https://github.com/eliottcassidy2000/math/blob/62be3e55a9b543ac0a531d848fc7cb0ff8828d44/research/gilbreath-scale-three-palindromic-wheel-through-nineteen.md) passes the wheels through 19 but fails the next. A different and much simpler common sign word defeats **all** the wheel obstructions. For every positive integer parameter q, and every positive scale s divisible by 3, there is a positive width-sharp palindromic tent whose label offsets are admissible at every prime. In particular no choice of additional finite wheels, or even all wheels, rules out scale 3 uniformly at large widths. Admissibility still does not prove that its labels can all be prime.

## Use one sign on the rising side, and its opposite on the falling side

Starting from two half-gaps of height m, take the prescribed signed increments −s,−2s,...,−qs. Reflect the list of half-gaps about its central gap (do not duplicate the central gap). The falling increments are therefore +qs,...,+s, followed by the final tie. This is a sharp-width tent: the first differences have magnitudes s(0,1,...,q,q,...,1,0).

Put c=s/3. The left-hand prime-label candidates, including both labels on the central gap, are the values of
```text
A(k) = a + 2m(k+1) − c(k³−k),      k=−1,0,...,q+1 .
```
This follows by summing the half-gaps m−s j(j+1)/2, or by subtracting each pair of consecutive cubic values. All full labels are either left labels or their reflections 2C−A(k), where C=(A(q)+A(q+1))/2. Every actual gap is even, so C is also integral. With α=q+1/2, at odd wheel primes one has
```text
A(α)−C = sα/4 .
```

## Solve one prime at a time without changing any signs

If p=2 choose a odd. For odd p dividing s, choose m=0 and a=1 mod p; all offsets then vanish modulo p.

Otherwise p>=5. Work in F_p.
- **If α is nonzero**, enforce C=0. For each choice of m there is a unique a satisfying it. The polynomial changes with m by the linear direction 2(k−α)m, and its value at k=α is the nonzero constant sα/4. Each of the other p−1 possible k rules out exactly one m. Consequently at least one of the p choices gives no root **anywhere in F_p**. The reflected values are negatives, hence also nonzero.
- **If α=0**, take m=0 and pick a so that 0 is outside the image of A(k)=a+c(k−k³). Such a exists: k=−1,0,1 all give zero for k−k³, so it is not a permutation. The reflected values have the same image, because C=a and k−k³ is odd.

These choices use the same literal sign word for all primes. Only the two freely chosen integers a and m have local residues. CRT realizes them simultaneously at all primes p<=2q+4, and we may lift m until m−sq(q+1)/2>0 and lift a until all labels are positive. For p>2q+4 the offsets cannot cover the whole field since there are only 2q+4 labels, so the resulting offset set is fully admissible. The first label produced by CRT is not claimed prime. Increasing it by a multiple of this finite modulus preserves all those unit tests, not the actual primality.

## Quantitative and exact check

For q=173, s=3, the all-minus rising word now passes every wheel through 349 (the largest prime below 350), including 23,29,31,41 and 269. At p=269 the **zero-centered** condition fails because α=0; allowing the nonzero center is essential. In this exceptional local case the construction permits a nonzero center. The code below works directly in true coordinates and checks all wheels.

```js
const q=173,s=3,n=2*q+4, c=s/3;
const mod=(x,p)=>(x%p+p)%p;
const prime=p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p>=2;};
const primes=Array.from({length:n-1},(_,i)=>i+2).filter(prime);
const residues=[];
for(const p of primes){
  let pair=null;
  if(p===2 || s%p===0) pair=[0,1];
  else for(let m=0;m<p;m++){
    const core=k=>mod(2*m*(k+1)-c*(k*k*k-k),p);
    const inv2=(p+1)/2, C0=mod((core(q)+core(q+1))*inv2,p);
    const aList=(2*q+1)%p===0 ? Array.from({length:p},(_,a)=>a) : [mod(-C0,p)];
    for(const a of aList){
      const C=mod(a+C0,p);
      if(Array.from({length:p},(_,k)=>{
        const v=mod(a+core(k),p);
        return v!==0&&mod(2*C-v,p)!==0;
      }).every(Boolean)){pair=[m,a];break;}
    }
    if(pair)break;
  }
  if(!pair)throw Error("wheel "+p);
  residues.push([p,...pair]);
}
if(residues.length!==70)throw Error("prime list");
let M=1n,m=0n,a=0n;
for(const [p,mp,ap] of residues){
 const z=BigInt(p);
 while(m%z!==BigInt(mp))m+=M;
 while(a%z!==BigInt(ap))a+=M;
 M*=z;
}
const mid=BigInt(s)*BigInt(q)*BigInt(q+1)/2n;
if(m<=mid)m+=M;
if(a<2n)a+=M;
const H=[m,m];
for(let j=1;j<=q;j++)H.push(H.at(-1)-BigInt(s*j));
const gaps=H.concat(H.slice(0,-1).reverse()), labels=[a];
for(const h of gaps)labels.push(labels.at(-1)+2n*h);
if(labels.length!==n || gaps.some(h=>h<=0n) ||
   primes.some(p=>labels.some(x=>x%BigInt(p)===0n)))throw Error("literal CRT lift");
```

This provides scale-three admissibility at every width, not slope optimality and not prime packets. For a **fixed** q,s,m the remaining prime assertion would be a finite set of linear shifts in just one variable, which the polynomial free-translation methods do not settle. Consecutive occurrence is stronger still.

## Actual prime tuples at fixed scale, when the translation remains free

Fix q and s with 3|s, and let z_j be the fixed integer height profile above. Write the label forms in (a,m) as a+2im+2s B_i, where B_i is the sum of the first i heights, for 0<=i<=2q+3. Their linear parts (1,2i) are distinct and nonproportional, even though the scale is **fixed**. Retain the admissible joint wheel class (a,m) mod M constructed above. At each wheel prime the forms are units, and at any other prime their number is smaller than p, so there is always an allowed a for any m. By [Green–Tao linear equations in primes](https://annals.math.princeton.edu/2010/171-3/p08), unconditional using the [inverse theorem](https://annals.math.princeton.edu/2012/176-2/p11) and its [erratum](https://terrytao.wordpress.com/wp-content/uploads/2024/04/erratum-4.pdf), the fixed congruence box X<=a,m<=2X contains a positive constant times X²/(log X)^(2q+4) genuine prime tuples asymptotically. All coordinates are comparable to X, the singular series is positive by the stated local witnesses and pairwise independence at large primes, and removing proper prime powers from weighted counts costs O(X^(3/2) (log X)^(2q+5)). This is an actual nonconsecutive occurrence theorem for every width at *scale exactly three*, not only when scale is variable. The additive translation in the gaps is large in this proof, so it supplies neither a minimal span nor a consecutive occurrence. In fact the comparable-height construction cannot be consecutive at sufficiently large X, by the prime number theorem.
