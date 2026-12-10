# Exact Ferrers atom signs from a two-form recursion

The [planted odd-seam boundary law](shannon_ferrers_critical_tail_atoms_and_planted_odd_seam_20261210.md) reduces the strict tail at Q^k to the sign of a residual Z. Here is an exact description of that residual and a rational certificate for its sign. In particular

| Q | P(Z>0), rigorously enclosed |
|---|---|
| 2 | (0.4437308, 0.4437311) |
| 3 | (0.2728527, 0.2728530) |
| 4 | (0.2073142, 0.2073146) |
| 5 | (0.1696838, 0.1696842) |

Thus the boundary split is not fair, even over F_2. This is for uniform marked tiles.

## The wing is two random linear forms per step

Start at a uniform central kernel of dimension s. Represent a uniform s-plane in a large coordinate space by the image of a uniform full-rank rectangular generator with s columns. Any fixed initial set of generator rows converges in TV to independent uniform vectors. At the next unprocessed coordinate the restriction of that coordinate to the surviving parameter subspace is a form ℓ. The upper row equation, whose diagonal is 1 and whose later entries are uniform, yields a second form v on the same subspace. If the central kernel does not contain the current coordinate basis vector, restriction to later coordinates is injective on the subspace (its earlier coordinates are already zero). In that event the random later entries give *exactly* an independent uniform form v, even with the diagonal contribution. The exceptional basis-vector event has probability O_Q(Q^(s−m)) at any single coordinate when the ambient size is m. For any fixed number of steps, condition on the full generator and use this uniform-form coupling, then let m grow. The limiting wing therefore evolves by independent uniform pairs on the current subspace, retaining ker ℓ ∩ ker v. The mark count at that step is the number of vectors with ℓ=1,v=0, and the mark weight is Q^j times that count at step j on the right. On the reflected odd left wing the first weight multiplier is Q² instead of Q, because reference exponent m exceeds the smaller side m−1 by one. The summands match the seam weights: on a board with n columns at coordinate j the original factor Q^(m−R_j) is the solution count times Q^(m−(n−j)). The finite-window proof and tail truncation in the planted-seam note let the paired-form description pass to the complete wing.

Let W_s denote the right-wing law with first multiplier Q and W_0=0. Let a=Q^s. The first nonzero pair of forms appears at a geometric time J≥1 with failure probability a^-2. Conditional on a nonzero pair, its possibilities (rank drop, mark count, number of pairs) are

    (1,0,Q(a−1));
    (1,Q^(s−1),a−1);
    (2,Q^(s−2),(a−1)(a−Q)), the last only for s≥2.

For rank one, the only successful pairs have v=0 and ℓ≠0. Rank two is always successful. If the chosen row of the table is (d,b,c), the recursion is W_s=Q^J(b+W'_(s−d)), independently of the later wing. In particular P(W_s=0)=∏_(j≤s)Q/(Q^j+1). All finite-threshold cumulative probabilities are rational: enumerate J with Q^J≤threshold, and once Q^J is larger only the zero event can contribute.

## Combine the two reflected wings

Let h=m−R for the (m−1)×m central cut of the odd tile. Given rank, its two kernel subspaces are independent uniform subspaces, because the two change-of-basis groups act independently. They are also independent of the first-tile entries in the two diagonal blocks. Thus given h the two wings are conditionally independent; their dimensions are h and h−1 respectively. The exact limiting residual is

    Z | h = W_h + Q W'_(h−1) − (Q^h−1)/(Q−1).

By the rectangular rank count,

    Pr(h=j)=C_Q Q^(-j(j−1)) /
       [∏_(1≤i<j)(1−Q^-i) ∏_(1≤i≤j)(1−Q^-i)],     j≥1,
    C_Q = ∏_(i≥1)(1−Q^-i).

The even law is given by the same two-form wings, using independent W_h,W'_h, the same central subtraction and the central square deficiency distribution. In particular the odd-to-even return in the [seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1796942710168639) also has an exact computable sign law.

## Rational replay

In the following replay the product C_Q is bounded above by its 24-term truncation and below by that truncation times 1−Q^-24/(Q−1). For Q≥2, C_Q≥1/4 (first factor ≥1/2, product of the remaining factors ≥1−Σ_(i≥2)Q^-i≥1/2). Thus total omitted rank probability for j>H is at most 32 Q^-H(H+1) by a geometric majorant. No simulation or floating-point roundoff is involved.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);const g=gcd(a,b);return [a/g,b/g]};
const add=([a,b],[c,d])=>f(a*d+c*b,b*d), mul=([a,b],[c,d])=>f(a*c,b*d), sub=([a,b],[c,d])=>f(a*d-c*b,b*d);
const less=([a,b],[c,d])=>a*d<c*b, one=f(1),zero=f(0);
function run(q,H=5){
const cache=new Map(), power=n=>q**n, Q=BigInt(q);
function z(h){let p=one;for(let s=1;s<=h;s++)p=mul(p,f(q,power(s)+1));return p}
function dist(h,t){
 if(t<0)return new Map();if(!h)return new Map([[0,one]]);
 const key=h+','+t;if(cache.has(key))return cache.get(key);
 let m=new Map(),plus=(k,p)=>m.set(k,add(m.get(k)||zero,p));
 const a=power(h);let j=1;
 for(;power(j)<=t;j++){
   const d=power(j),den=Q**BigInt(2*h*j);
   const types=[[1,0,q*(a-1)],[1,power(h-1),a-1]];
   if(h>=2)types.push([2,power(h-2),(a-1)*(a-q)]);
   for(const [r,x,c] of types) for(const [y,p] of dist(h-r,Math.floor(t/d)-x))plus(d*(x+y),mul(f(c,den),p));
 }
 plus(0,mul(f(1,Q**BigInt(2*h*(j-1))),z(h)));
 cache.set(key,m);return m;
}
let C=one; for(let j=1;j<=24;j++){let a=Q**BigInt(j);C=mul(C,f(a-1n,a));}
const C0=mul(C,sub(one,f(1,(Q-1n)*Q**24n)));let ans=zero;
for(let h=1;h<=H;h++){
 let t=(power(h)-1)/(q-1),p=zero;
 for(const [x,a] of dist(h,t))for(const [y,b] of dist(h-1,Math.floor((t-x)/q)))p=add(p,mul(a,b));
 let w=f(1,Q**BigInt(h*(h-1)));for(let j=1;j<=h;j++){let a=Q**BigInt(j);for(let c=0;c<1+(j<h);c++)w=mul(w,f(a,a-1n));}
 ans=add(ans,mul(w,sub(one,p)));
}
// The finite-products denominator is >= C_Q^2; C_Q>=1/4 for q>=2.
return [mul(C0,ans),add(mul(C,ans),f(32,Q**BigInt(H*(H+1))))];
}
for(const [q,l,u] of [[2,4437308,4437311],[3,2728527,2728530],[4,2073142,2073146],[5,1696838,1696842]]){
 const [a,b]=run(q);if(!less(f(l,1e7),a)||!less(b,f(u,1e7)))throw Error(q);
}
```
