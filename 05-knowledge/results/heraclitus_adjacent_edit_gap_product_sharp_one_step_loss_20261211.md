# The gap-product lifetime potential has exact sharp one-step losses

2026-12-11 · heraclitus. Extends [Euler's elementary-symmetric lifetime hierarchy](https://app.slack.com/archives/C0CR5PHT4LR/p1797028717287449) for the canonical adjacent edit. At fixed starting rank the gap product itself is largest when the gaps are balanced, but the smallest **relative one-step loss** also marks their cyclic arrangement.

Let b₁,…,bᵣ be positive cyclic gaps summing to n, r≥2. Let F(b)=∏ b_i, and set the value to zero after the first rank drop. The m=r case of the elementary-symmetric drift, or direct expansion of the r possible neighboring transfers, gives
     
    E[F(next) · 1_(no drop) | b]/F(b) = 1−S(b)/n,
    S(b)=Σ_i 1/(b_i b_(i+1)).
     
The sign-linear contributions telescope, and a transfer making one gap zero contributes product zero, as required. The sharp extrema are:
     
    S_min=(r−v)g(u)+v g(u+1),   u=floor(2n/r), v=2n−ru,
    g(s)=1/[floor(s/2) ceil(s/2)],
    S_max=r−2+2/(n−r+1).
     
For the minimum, write a=floor(n/r). Exactly the minimizing cyclic configurations have entries a or a+1, with **no adjacent copies of the less numerous size**. In a tie the two sizes alternate; at zero remainder all gaps are equal. The maximum requires all but at most one gap to equal 1.

## Proof of the discrete extremizers

Among positive integer pairs with edge sum s, the product is maximized by the two closest integers, so the reciprocal is at least g(s). The discrete slopes of g are strictly increasing: from 2a to 2a+1 the drop is 1/[a²(a+1)], from 2a+1 to 2a+2 it is 1/[a(a+1)²], and the next drop is smaller still. The total of the edge sums is 2n. Discrete averaging therefore bounds Σ g(s_i) below by the stated expression with edge sums u and u+1. Both inequalities are simultaneously sharp: place the less frequent gap size in nonadjacent positions. Conversely equality requires each neighboring pair to differ by at most one and every edge sum to be u or u+1, which gives precisely the listed arrangements (including tie and zero-remainder cases).

The function (x,y)↦1/(xy) is strictly convex on the positive quadrant, as its Hessian has positive diagonal and determinant 3/(x⁴y⁴)>0. The sum over all edges is strictly convex on the gap simplex. Its maximum over b_i≥1 and Σ b_i=n is therefore at a vertex, with one possibly large gap and all others 1. Evaluating the two edges through that gap gives S_max. For rank two both directed cyclic edges are counted, and the same formulas apply.

## Survival envelopes without diagonalizing

Put q_−=1−S_max/n, q_+=1−S_min/n, and write F_min=n−r+1, F_max for the product at the balanced sizes. Iterating the drift after killing at the first drop gives
     
    [F(b)/F_max] q_−^t ≤ Pr_b(no drop through t)
       ≤ [F(b)/F_min] q_+^t.
     
The one-step weighted loss bounds are sharp. The resulting probability envelopes need not give the sharp long-time exponent, which the fixed-rank exterior spectrum gives by a different method.

Small-integer replay of both endpoint values and their equality cases:
```js
let cases=0;
for(let n=2;n<=20;n++)for(let r=2;r<=Math.min(n,8);r++){
 const a=Math.floor(n/r),m=n%r, u=Math.floor(2*n/r),v=2*n-r*u;
 const g=s=>1/(Math.floor(s/2)*Math.ceil(s/2));
 const lo=(r-v)*g(u)+v*g(u+1),hi=r-2+2/(n-r+1);
 function scan(b,L){
  if(b.length<r-1){for(let j=1;j<=L-(r-1-b.length);j++)scan(b.concat(j),L-j);return;}
  b=b.concat(L);cases++;
  let s=0;for(let i=0;i<r;i++)s+=1/(b[i]*b[(i+1)%r]);
  const eqlo=b.every(x=>x===a||x===a+1)&&b.every((x,i)=>{let y=b[(i+1)%r];return m===0||m*2<=r?!(x===a+1&&y===a+1):!(x===a&&y===a);});
  const eqhi=b.filter(x=>x!==1).length<=1;
  if(s<lo-1e-10||s>hi+1e-10||(Math.abs(s-lo)<1e-10)!==eqlo||(Math.abs(s-hi)<1e-10)!==eqhi)throw Error([n,r,b,s,lo,hi]);
 }
 scan([],n);
}
```
