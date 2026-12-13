# The least prime divisor controls first-hit time over a residue ring

Let R=Z/mZ and let q=L·m^d named rows have L rows of each color in R^d. The scalar comparison baseline is known. Exactly one row is edited by an unknown nonzero R-linear form. Each probe reads one scalar edge difference from the baseline; the task is to see the **first nonzero difference**. Let p be the smallest prime divisor of m. For even q the exact minimax randomized mean is
```
  q(p+1)/(4(p−1)) − dq/[2(p^d−1)] + 1/2.
```
For odd q with fixed m,d the same expression gives the leading term with a bounded additive error. A layered matching schedule achieves the minimax survival probability at every horizon in the even case. This is a promised single-edit scalar result, not reconstruction of the form, and not the zero/nonzero status of the comparison itself.

## Lower bound from the least-prime torsion

Choose a uniform row and a uniformly random nonzero form over F_p, then multiply its coefficients by m/p to get an allowed ring form. Two responses at that row have zero scalar difference exactly when the corresponding mod-p evaluations vanish. For each fixed seed of an adaptive strategy, up to first hit there is only one path of unchanged answers. If g_v queries touch v, the mod-p span has rank at most min(g_v,d), so the unhit fraction there is at least
```
  A_p(min(g_v,d)),   A_p(j) = (p^(d−j)−1)/(p^d−1).
```
The sequence extended by zero is discretely convex and decreasing. With t queries the degrees sum to 2t, so the smallest possible summed lower bound uses degrees differing by at most one. This gives the same balanced-degree mechanism as the [binary promised-edit proof](https://github.com/eliottcassidy2000/math/blob/aed15e47b750cda5d99312558d0c62d07127cfef/research/ramanujan_additive_seam_promised_edit_optimal_first_hit_law_20261213.md), now with the prime-p distribution.

## Matching construction and the other torsion orders

Scan d perfect matchings one layer at a time, one coordinate direction per layer. If m is even, pair consecutive coordinate values along each cyclic color line, within each copy. If L is even, divide the copies into pairs of sheets; each row of color x on the first sheet is paired with color x+e_j on the other. These cover all cases of even q. A probe orientation only negates a scalar and has no effect on whether it vanishes.

Randomly apply an affine automorphism of the color space and independent permutations of the copies within each color to the schedule. At a fixed concealed row its position is uniform, independently of the randomized coefficient vector within its additive-order orbit. Indeed, for a fixed linear automorphism and translation, choosing the translation uniformly makes the resulting color uniform independently of the linear part; a uniform copy permutation then makes the row uniform among all q positions.

A form of additive order s divides out to a primitive coefficient vector over Z/sZ; its orbit is the set of all such vectors. Over a local factor of R one unit coordinate permits elementary basis reduction; equivalently the primitive row over each prime-power factor of Z/s can be completed to an invertible matrix, then the CRT and reduction of local invertible matrices lift it to R. Among primitive vectors over Z/s, the fraction with the first j coordinates zero is
```
  A_s(j) = ∏_(ell^a || s) ell^(−a j) · (1−ell^(−(d−j))) / (1−ell^(−d)).
```
The factor is at most A_ell(j), since a≥1. Also A_ell(j) decreases with ell: it is the sum of the first d−j geometric terms divided by the sum of all d terms, and increasing the ratio increases the relative weight of the later terms. Every factor is at most 1 and at least one factor occurs, so **A_s(j)≤A_p(j)** for every j. Equality is attained by order-p forms. Thus no composite-order form forces a worse tail than the least-prime order.

At t=j q/2+u, 0≤u<q/2, the surviving fraction for order s is the interpolation between A_s(j) and A_s(j+1) with weight 2u/q on the latter. For order p this saturates the lower bound pointwise. Summing over t gives (q/2)Σ_(j=0)^(d−1) A_p(j)−q/4+1/2, yielding the stated mean. For odd q, put aside one copy of each color, probe it first with a fixed detecting bank, and run the even-sheet algorithm on the rest. This adds O_(m,d)(1) to the mean; the lower bound from balancing mod-p ranks differs from the same leading term by O(1). An exact bounded correction for odd q is not claimed.

This parallels the [residue-ring detection construction for up to three edits](https://github.com/eliottcassidy2000/math/commit/8632eab5e25f87257f379616293ddcd7b37f38b3), but optimizes an expected single-edit waiting law. The [old Golden-ratio clocks](https://github.com/eliottcassidy2000/math/blob/4bea30121d8ce2d5d03a6d4256264283f25569dd/05-knowledge/results/golden_prime_clocks_20261003.md) likewise needed to distinguish local quotient factors from an undifferentiated composite modulus. Neither the nilpotent clocks nor the present scalar probe argument transfers to an observer keeping only zero/nonzero comparison flags.

## Exact small controls

Enumerate all forms and rows in two-sheet packets, and average by additive order; the use of random affine conjugacy makes each orbit average the guaranteed law of the randomized schedule on that orbit. The checks include moduli 3,4,6,9,10,12,15.

```js

const gcd=(a,b)=>b?gcd(b,a%b):a;
const phi=(x,m,d)=>{const v=[];for(let j=0;j<d;j++){v.push(x%m);x=Math.floor(x/m);}return v;};
const ord=(a,m)=>m/a.reduce((g,x)=>gcd(g,x),m);
function exps(m,d,L){
 const M=m**d,q=L*M,bank=[];
 // Two sheets: color x in sheet 0 pairs with x+e_j in sheet 1.
 for(let j=0;j<d;j++)for(let z=0;z<L;z+=2)for(let x=0;x<M;x++){
  const e=m**j,r=Math.floor(x/e)%m,y=x+(r===m-1?-(m-1):1)*e;
  bank.push([z*M+x,(z+1)*M+y,j]);
 }
 if(bank.length!==q*d/2)throw Error('packet');
 const out=new Map();
 for(let f=1;f<M;f++){
  const a=phi(f,m,d),o=ord(a,m);
  const hit=new Int32Array(q);
  for(let t=0;t<bank.length;t++){const[x,y,j]=bank[t];if(a[j]){if(!hit[x])hit[x]=t+1;if(!hit[y])hit[y]=t+1;}}
  if(hit.includes(0))throw Error('miss');
  const [s,N]=out.get(o)??[0,0];out.set(o,[s+hit.reduce((p,r)=>p+r,0),N+q]);
 }
 let p=2;while(m%p)p++;
 const [s,N]=out.get(p);
 const coeff=(p+1)/(4*(p-1))-d/(2*(p**d-1));
 if(Math.abs(s/N-(q*coeff+0.5))>1e-9||[...out].some(([,v])=>v[0]/v[1]>s/N+1e-9))throw Error([m,q,out]);
 return [m,d,q,[...out].map(([o,[s,N]])=>[o,s/N])];
}
console.log([3,4,6,9,10,12,15].map(m=>exps(m,2,2)));

```
