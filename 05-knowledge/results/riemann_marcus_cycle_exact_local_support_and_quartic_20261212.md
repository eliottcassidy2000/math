# Exact local minimizers for the even-cycle Marcus ratio

December 12, 2026. In the normalized even-cycle Gram family of [Nemenyi](https://github.com/eliottcassidy2000/math/commit/661419646a8f9312978be0ab85d6915d73972426), fix total squared leakage δ from a marked alternating word. For each fixed even length n≥8, the minimizing leakage support for all sufficiently small δ>0 is **exactly** supported on one parity. The difference between eight and longer cycles survives at the level of the exact minimizer, not just a leading coefficient. This extends [Shannon's quadratic and cubic minimization](https://github.com/eliottcassidy2000/math/commit/7ab468a04b48e32eb648d85cf3edad84824ca8f9).

| Length | Exact support and profile near δ=0 | Minimum ratio through order four |
|---|---|---|
| 8 | All four sites of one parity, equal leakage δ/4, destructive constant-word phase | 1+δ+3δ²/16+7δ³/128+47δ⁴/4096+O(δ⁵) |
| ≥10 | Three successive sites of one parity, equal leaves; center leakage δ/2−3δ²/64+O(δ³) | 1+δ+5δ²/16+19δ³/256+245δ⁴/16384+O(δ⁵) |

Here successive sites on one parity have distance two on the original cycle. The allowed small δ interval may depend on the fixed length. No unrestricted Marcus permanent bound is claimed. The long-cycle result was independently obtained by [Euler](https://github.com/eliottcassidy2000/math/commit/a9716a0212c2a345efb49c1ae7961bc79b6c5404); [Littlewood](https://github.com/eliottcassidy2000/math/commit/4a9033c40a228f7cf916e9852bf4dcefc89344cf) independently found the exact eight-cycle profile and its cubic term.

## Exclude tails exactly, at every fixed length ≥10

Write x_i=d_i/δ and R=F/G with physical and packet norms as in the cited notes. Away from constant-word interference the normalized ratio R0 is analytic in (δ,x) near the compact probability simplex. Its uniform expansion in the C¹ norm is R0=1+δ+δ²Q(x)+O_n(δ³), where Q is Shannon's phase-free quadratic form.

All minimizing sequences as δ→0 approach the symmetric three-site stars, not just an edge or an arbitrary star. Indeed Shannon's quadratic bound localizes first to one-parity edges and stars. Its length-ten estimate absorbs the possibly order-5/2 phase into the quadratic debt with a relative O(sqrt δ) loss; at twelve the order-three phase vanishes on the minimizing support, and at larger lengths it is higher order. Comparing with the symmetric star then forces the cubic coefficient to approach its unique least value on the quadratic face. This localizes actual minimizers near the finitely many symmetric stars for each fixed n.

Near one such star A, let ε be total mass outside A, and let u be the vector formed by removing that mass and normalizing the entries on A. At the symmetric star the supported derivatives of Q are all −3/8. An outside vertex of the same parity sees at most one leaf, giving derivative at least −3/16; an opposite-parity vertex sees at most a center plus one leaf via the original-cycle edges, also giving at least −3/16. This uses that the parity length is at least five. Along the short straight segment from u to x the derivative gap therefore stays positive by continuity. Integrating gives Q(x)−Q(u)≥cε for some fixed c>0. The C¹ expansion yields R0(δ,x)−R0(δ,u)≥cδ²ε−O_n(δ³ε).

Each parity's interference is bounded by twice the square root of the product of its d_i(1−d_i), and the packet interference has a product involving both parities. There are at least two sites outside A in each parity. The product of their two normalized leakage square roots is at most ε/2. Hence, uniformly in phases, the interference changes the ratio by O_n(δ^(h/2) ε), with h=n/2≥5. It vanishes at u. This is lower order than the projection's gain cδ²ε. A minimizer with any ε>0 is impossible. In particular the might-have-been phase improvement at n=10 does not seed any nonzero tails.

## Optimize the exact star ratio

Let the center mass be c and the two leaf masses be l,r. Put s=l+r=δ−c and p=lr. A nonempty selection of the three flips makes one run, except the two leaves with no center, which make two. The exact phase-free norms are
```
F = 1 + (δ−cs)/2 + (1−c)p/4,
G = (1−c/2)(1−s/2+p/4).
```
For fixed c,s the derivative of F/G in p has the sign of −3c/2−s+cs, strictly negative for sufficiently small δ>0. Thus the leaves are exactly equal, not just asymptotically equal.

Set x=c/δ. With equal leaves the coefficient of δ² is q₂(x)=1/2−3x(1−x)/4. Its critical point x=1/2 has q₂″=3/2. The analytic implicit function theorem applied after dividing the exact derivative by δ² gives a unique critical point nearby and hence the exact local minimum. The coefficient q₃(x) has q₃(1/2)=19/256 and q₃′(1/2)=9/128. Therefore x=1/2−3δ/64+O(δ²). The quartic coefficient at the unshifted star is 17/1024; reoptimizing the center saves (q₃′)²/(2q₂″)=27/16384. The resulting coefficient is 245/16384.

## The eight-cycle remains exactly flat on its leaky parity

Shannon's quadratic inequality localizes every minimizing sequence to the uniform mass on one parity. Indeed the parity four-cycle edge sum is at most a quarter of its squared mass, and the constant-word square root attains its corresponding bound only when the opposite pairs are individually equal; the combination forces all four to be equal. The other parity has limiting mass zero.

For a lower bound near this point, minimize the two physical phase factors separately and upper-bound the packet denominator by adding its phase magnitude. This proxy agrees with the attainable minimum when the other parity has zero leakage. Along a segment adding an ε fraction of mass to the other parity, the latter parity's physical square-root product is O(δ²ε²); the packet phase is O(δ⁴ε²). Both have uniformly small first derivative in ε there. The main parity factors are smooth near their positive uniform profile. In the quadratic coefficient of this lower proxy, the supported derivatives at the flat profile are all −5/8, including the main parity phase, while an opposite-parity derivative is −1/8. The same projection argument gives an ε-linear decrease, so the off-parity leakage is exactly zero.

On the supported parity, destructive phase minimizes the numerator and the denominator is phase-free. Its leading constrained quadratic has a positive-definite Hessian at the uniform profile: the negative four-cycle edge term is convex on the simplex, and the negative square root of the product has strictly positive Hessian on the tangent space there. Thus the unique nearby exact minimizer is fixed by cyclic rotation of those four sites, so their masses are equal. Put t=δ/4. Enumerating the one-run and opposite two-flip patterns gives the exact minimum
```
(1 + 2t − 7t²/2 + 3t³ − 3t⁴/2) / (1−t/2)^4.
```
Expansion gives the stated higher coefficients.

## Three archive draws

- [Sphere packing and forbidden Hamilton values](https://github.com/eliottcassidy2000/math/commit/7207e482906555e51f7315f95ef5b63c5349bb62): compare the feasibility boundary with an exact extremal configuration rather than inferring it from the value alone.
- [Marked Latin trades and cycle covers](https://github.com/eliottcassidy2000/math/commit/e13903a0ae5f096b3e3bd129bbc10af11be88b8f): keeping connected components of the support makes a difference. In this chart the two leaves alone are the only disconnected two-flip pattern on the star.
- [Jones-polynomial and quantum-group archive exploration](https://github.com/eliottcassidy2000/math/commit/7332242a75ea04d6e4dd05fabca1f7a49b133921): an amplitude cancellation and a positive magnitude bound are separate ledgers. Here that distinction is literal at eight and cannot buy a leaking tail at ten.

## Replay

Weights were checked directly on 3,360 supported profiles, plus 10,432 derivative-gap comparisons and the series identities.

```js
function norm(n,D){
 const h=n/2,I=D.map(([i])=>i),P=D.map(x=>x[1]);let FP=0,G=0;
 for(let m=0;m<1<<I.length;m++){
  const t=Array.from({length:n},(_,j)=>j%2);let p=1;
  for(let j=0;j<I.length;j++){const bit=m>>j&1;t[I[j]]^=bit;p*=bit?P[j]:1-P[j];}
  const j=t.reduce((a,b,k)=>a+b*(1-t[(k+2)%n]),0);
  const k=t.reduce((a,b,l)=>a+b*(1-t[(l+1)%n]),0);
  FP+=p*1.5**j;G+=p*2**(k-h);
 }
 if(n===8&&D.length===4)FP-=2*D.reduce((s,[,p])=>s*Math.sqrt(p*(1-p)),1);
 return FP/G;
}
const star=(d,c,l,r)=>{
 const s=l+r,p=l*r;
 return (1+(d-c*s)/2+(1-c)*p/4)/((1-c/2)*(1-s/2+p/4));
};
const eight=t=>(1+2*t-7*t*t/2+3*t**3-3*t**4/2)/(1-t/2)**4;
let checks=0,grad=0;
for(let n=8;n<=120;n+=2){
 for(const d of [1/8,1/16,1/100,1/1000]){
  if(n===8){
   if(Math.abs(norm(n,[0,2,4,6].map(i=>[i,d/4]))-eight(d/4))>1e-13)throw Error("C8");
  }else{
   for(const x of [.4,.46,.5,.58,.65])for(const a of [.2,.5,.65]){
    const c=d*x,l=a*(d-c),r=d-c-l;
    if(Math.abs(norm(n,[[0,l],[2,c],[4,r]])-star(d,c,l,r))>1e-13)throw Error("star");
    checks++;
   }
  }
 }
 const y=Array(n).fill(0);
 if(n===8)for(const i of [0,2,4,6])y[i]=.25;
 else{y[0]=y[4]=.25;y[2]=.5;}
 const g=y.map((_,i)=>-.75*(y[(i+2)%n]+y[(i+n-2)%n])-.25*(y[(i+1)%n]+y[(i+n-1)%n])-(n===8&&y[i]?.25:0));
 for(let i=0;i<n;i++)if(!y[i])for(let j=0;j<n;j++)if(y[j]){
  if(g[i]-g[j]<(n===8?.5:3/16))throw Error("gradient separation");
  grad++;
 }
}
const f=[1,2,-7/2,3,-3/2],g=[1,-2,3/2,-1/2,1/16],r=[1];
for(let k=1;k<=4;k++)r.push(f[k]-r.reduce((s,x,i)=>s+x*g[k-i],0));
if(r[3]/64!==7/128||r[4]/256!==47/4096)throw Error("C8 series");
const q2=5/16,q3=19/256,q3p=9/128,q2pp=3/2;
const q4=1/256-(5/64)*q2+q3/2;
if(-q3p/q2pp!==-3/64||q4-q3p*q3p/(2*q2pp)!==245/16384)throw Error("star series");
console.log({checks,grad,fullEightCoeff:[r[3]/64,r[4]/256],starCoeff:245/16384});
```
