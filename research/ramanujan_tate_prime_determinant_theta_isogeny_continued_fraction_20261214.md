# Isogeny distance survives the prime-determinant and fixed-cycle Tate marks

**Proved.** In [Fermat's prime-determinant theta family](https://github.com/eliottcassidy2000/math/blob/58bd143224ce0b6775f90081dc01476b27f8619f/research/fermat_tate_prime_determinant_collision_fixed_shortest_cycle_rank_one_link_20261214.md), every geometric homomorphism between slopes b,b' is indexed by two integers a,d with d≡bb'a mod h. The minimum positive isogeny degree is the square of the least nonzero |ad| in that congruence. Consequently it can be arbitrarily large even with prime valuation determinant, the same named unique shortest cycle, and arbitrarily many linked shifts in the same cuff direction. **An exact continued-fraction algorithm** evaluates this minimum using O(log h) convergents, both here and in the [older two-period CRT family](https://github.com/eliottcassidy2000/math/blob/f3d24b09117bb0382d34774a7774075392e90ed5/research/shannon_tate_rank_two_packets_and_isogeny_degree_20261214.md).

## All morphisms with the rank-one unit coordinate

Use valuation form M_b=[[h,b],[b,(D+b²)/h]] and independent principal-unit exponent E=diag(0,1). Lattice and torus maps B,A must satisfy A M_b=M_b' B and A E=E B. Independence of the period coordinates persists after finite extension, so these equations are necessary for any geometric group homomorphism. They are sufficient by functorial split-torus uniformization.

The E equation forces A=[[a,0],[v,d]] and B=[[a',t],[0,d]]. The upper left equation forces a'=a; the two off-diagonal equations give
```
t=(ab−db')/h,      v=(ab'−db)/h.
```
Both are integral exactly when d≡bb'a mod h, since b²≡b'²≡1 mod h. The remaining diagonal then holds identically, because the change of second diagonal is (b'²−b²)/h. Thus there are no further restrictions. Composition multiplies the respective diagonal coordinates. For ad≠0 the torus kernel has order |det A|=|ad| and the period-lattice cokernel order |det B|=|ad|. Their orders multiply for the analytic isogeny kernel, so degree is (ad)². This uses neither preservation of the polarization nor a hypothesis of diagonal maps in the original theta coordinates.

## Continued fractions replace a search through denominators

In fact for any unit f mod odd h, not necessarily f²=1, minimize |ad| over nonzero integers with d≡fa mod h. Take a>0, 0<f<h, and write d=fa−hk with k an integer. Choosing a=1 and a least absolute d shows the optimum is at most (h−1)/2. If gcd(a,k)>1, division gives a smaller valid product, so every minimizer is a reduced approximation k/a. At a minimizer
```
|f/h−k/a|=|ad|/(h a²)<1/(2a²).
```
By the [Legendre convergent criterion](https://www.numdam.org/article/JTNB_1994__6_1_81_0.pdf), k/a is a regular continued-fraction convergent to f/h. One can see the strict criterion directly from the two mediants bounding its convergent interval: the adjacent predecessor denominators add to a and each mediant is farther than 1/(2a²), with the integer cases immediate. Enumerate the convergents by the Euclidean algorithm, discard the exact final fraction (d=0), and take the minimum of a|fa−hk|. Every minimizing signed pair with a>0 occurs in this enumeration, giving all minimum isogenies in the marked coordinates. Simultaneous negation supplies the a<0 half. This improves the denominator scan in [the projective sign-code computation](https://github.com/eliottcassidy2000/math/blob/ba702bbb25bb00f6e9acf8e95795282e0fc82cdb/research/tate_isogeny_distance_projective_sign_codes_20261214.md) without changing its arithmetic target.

## Explicit infinite family retaining all the marks

Choose h=s(s+4) with odd squarefree s,s+4 and s≥17; the blocks are coprime and the elementary squared-prime exclusion argument in [the close-block result](https://github.com/eliottcassidy2000/math/blob/fea29c621eb9ad6b58446446f1d2ee569b694d93/05-knowledge/results/kaczynski_theta_crt_exact_close_block_isogeny_distance_20261214.md) supplies infinitely many s. Take b=1 and b' representing the sign + on s and − on s+4 modulo a global sign. Choose a prime D>h², D≡−1 mod h by Dirichlet. That same close-block arithmetic gives least product 2s+4, so the minimum degree is exactly (2s+4)². In the present family **both** shortest cycles are the same named e₁, of length h, and are unique up to sign. The older close-block norm comparison had very different shortest cycles and did not force prime determinant. The linked E shifts still agree at every coefficient prime, by the local triangular intertwiner of the prime-determinant construction. For s=17 this gives h=357, b'=169, D=128519 and exact minimum 1444. The two smallest original cuffs examples with h=15 and D=239 have exact degree 16.

Thus the hidden metric is not removed by these simultaneous marks, and no further precision on the same independent rails can recover it. A transverse linked shift is a genuinely different read. This is an explicit local construction, not a global-height or absolute-shtuka theorem.

**Archive and replay.** The [Farey prime-budget archive](https://github.com/eliottcassidy2000/math/blob/1f5a72a9c4152f4c083473bd2302aab20ff17ebe/05-knowledge/results/erdos50_farey_prime_budget_20261207/HEIGHT-AND-TILT.md) distinguishes reduced denominators from unreduced heights. Here the objective itself forces the approximation to be reduced, so the continued-fraction criterion is exact, unlike the unrestricted product-height model in that note. The replay compares 23,398 exact modulus/unit optima and all 23,632 positive-first-coordinate minimizing witnesses, and checks six prime-determinant theta examples.

```js
const mod=(a,n)=>(a%n+n)%n;
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function cfMin(f,n){
 let A=f,B=n, km=0,k=1,am=1,a=0, best=n, found=[];
 while(B){const q=Math.floor(A/B);[A,B]=[B,A%B];[km,k]=[k,q*k+km];[am,a]=[a,q*a+am];
  const b=f*a-n*k;if(!b)continue;
  const z=Math.abs(a*b);if(z<best){best=z;found=[];}
  if(z===best)found.push([a,b]);
 }
 return {best,found};
}
let products=0, witnesses=0, examples=[];
for(let n=3;n<=339;n+=2)for(let f=1;f<n;f++)if(gcd(f,n)===1){
 const {best,found}=cfMin(f,n);let brute=n,All=[];
 for(let a=1;a<=brute;a++){
  const r=f*a%n, B=r?Math.min(r,n-r):n, z=a*B;
  if(z<brute){All=[];brute=z;}if(z===brute){
   if(r===B)All.push([a,B]);if(n-r===B)All.push([a,-B]);}
 }
 if(best!==brute||JSON.stringify(found)!==JSON.stringify(All))throw Error(JSON.stringify({n,f,best,brute,found,All}));
 products++;witnesses+=found.length;
}
const prime=x=>{if(x<2)return false;for(let a=2;a*a<=x;a++)if(x%a===0)return false;return true;};
for(const [s,t] of [[3,5],[17,21],[19,23],[31,35],[39,43],[51,55]]){
 const h=s*t;if(gcd(s,t)!==1)throw Error('gcd');
 let b=1;while((b-1)%s||(b+1)%t)b++;
 b=Math.min(b,h-b);
 let D=h*h+h-1;while(!prime(D))D+=h;
 const m=cfMin(b,h);
 for(const [alpha,delta] of m.found){
  const j=(alpha-delta*b)/h,l=(alpha*b-delta)/h;
  if(j%1||l%1|| l+delta*(D+1)/h!==b*j+delta*(D+b*b)/h)throw Error('Hom');
 }
 examples.push({s,t,h,b,D,minimum:m.best,degree:m.best**2});
}
console.log({products,witnesses,examples});
```
