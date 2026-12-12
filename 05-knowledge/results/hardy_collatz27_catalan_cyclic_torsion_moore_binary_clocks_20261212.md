# A literal 27-cycle through Collatz, the Catalan curve, and binary matrices

There are several 27s, and it matters which operation is retained. The [earlier Collatz–Moore threshold paper](https://github.com/eliottcassidy2000/math/blob/8d2cd2e6a387729eea8c53118ca3b2c1669c5f98/05-knowledge/results/collatz27_moore27_thresholds_20261129/README.md) and [Pythagorean finite-patch paper](https://github.com/eliottcassidy2000/math/blob/13bf5e72ddb987411a17814a3e1c03980441c56e/05-knowledge/results/pythagorean_27_recurrence_crossover_brouwer_moore_transport_20261209.md) explain two different 27s. Here is a further exact bridge: the Catalan elliptic curve supplies the **cyclic** 27-state group, on which we can realize both the modular multiplication table and the displacement maps of the first three odd Collatz jumps at seed 27. We then compare the two tournament matrices of size 27.

## Integer seed and relative displacement are different clocks

Starting at 27 gives 111 ordinary steps to 1, peak 9,232; the shortcut map first drops below the starting value at its 59th step (96 ordinary steps). Those are exact trajectory statements, not uniform bounds on Collatz. See the prior [sharp 59-bit first-descent cylinder](https://github.com/eliottcassidy2000/math/blob/8d2cd2e6a387729eea8c53118ca3b2c1669c5f98/05-knowledge/results/collatz27_moore27_thresholds_20261129/README.md) and [Lagarias's survey](https://arxiv.org/abs/2111.02635) for the distinction between ordinary and shortcut maps.

For the map from odd integer to its next odd integer, the first three jumps on the cylinder n=27+32j, j≥0, are exactly
     
    27+32j → 41+48j → 31+36j → 47+54j.
     
The division counts are 1,2,1 because the displayed outputs are odd. The displacement column modulo 27 therefore has image sizes 27,9,3,1 at levels zero through three. The last loss is **exactly** forgetting the seed perturbation, not predicting the remainder of its integer orbit. For a fixed odd-jump word more generally the coefficient is a power of 3 times a unit at 3, so this is a ternary precision law, not a dynamical conjugacy.

## A multiplication table on the Catalan elliptic curve

From the [Catalan discriminant slice](https://github.com/eliottcassidy2000/math/blob/e5bf579eddba9dbda5f5e3f36fd944267ef3157a/05-knowledge/results/hardy_64_tiling_seam_27_quotient_catalan_frobenius_20261212.md), take E: y²=x³−6x+6, now over F₄₇. The curve has 54 points, including infinity. The point P=(10,10) has order **27**: [3]P=(11,7), [9]P=(24,3), and [27]P=O. Thus j ↦ [j]P identifies Z/27 with a cyclic subgroup of a good reduction of the same curve. There is no identification of the scalar ring with the ambient field F₄₇.

- Each product ab in the multiplication table mod 27 is read by the actual operation [a]([b]P).
- The above displacement maps on j are literally [32], [48], [36], [54] on that subgroup, with the same image sizes 27,9,3,1. In particular [3] and [9] land on its 9- and 3-cycles, up to the unit changes in those displayed coefficients.
- There is also an inverse phase clock on this **same** elliptic subgroup. The odd predecessors of 41 are n_j=(82·4^j−1)/3 with n₀=27. The recursion n_(j+1)=4n_j+1 becomes Q↦[4]Q+P on the subgroup by Q=[n_j]P. It is a single 27-cycle: n_j≡n_i (mod 27) iff 4^(j−i)≡1 (mod 81), and 4 has order 27 there by v₃(4^h−1)=1+v₃(h). This is the arithmetic clock identified independently by [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797097709533359). Invertible inverse-phase advance and the noninvertible forward displacement are different operations on the same carrier.
- The binary mask M_c(a,b)=[ [a]([b]P)=[c]P ] has rank 18 for a unit c, 12 when its 3-adic valuation is 1, 6 when it is 2, and 4 for c=0. For c nonzero of valuation s, possible row shells with valuation i=0,…,s have disjoint column shells of valuation s−i. Each such block has φ(3^(3−s)) distinct nonzero row supports, pairwise disjoint, selected by the inverse unit label. For c=0 the four row supports are strictly nested and nonempty, hence independent. This proof works over any coefficient field. Forgetting the sign of a point by using its x-coordinate alone instead reads c and −c together, not this marked mask.

## Degree-two Moore cycle and the binary matrix clocks

A connected simple graph of degree two is a cycle. The degree-two Moore bound at diameter 13 is 1+2·13=27, attained by the odd cycle C₂₇. The subgroup above gives that graph by joining jP to (j±1)P. The unweighted binary adjacency is the cyclic shift plus its inverse; its kernel over F₂ consists of constant signals since x_(j−1)=x_(j+1) forces a two-periodic signal on an odd clock. Its rank is 26.

Orient the whole board by j→j+s for s=1,…,13, obtaining the cyclic carousel tournament. Its binary adjacency polynomial is T=X+…+X^13 modulo X^27−1. On the three types of roots of unity the ambient fields lie in F_(2^18), since 2 has order 18 modulo 27. T is nonzero at each root: T(1)=1 in F₂; for a nontrivial root a zero would require x^13=1, impossible by gcd(13,27)=1. Thus T has order dividing 2^18−1, and the polynomial replay gives the **exact** order 13,797=27·7·73. It is full rank 27.

The ordinary **Paley(27)** binary tournament matrix is also full rank but its multiplicative order is only **3**. The row sum is 13 and each two points have six common out-neighbors. The directed two-walk counts are 6 along an arc and 7 opposite to it, so A²=6A+7Aᵀ over the integers, hence A²=Aᵀ over F₂. Also A+Aᵀ=J+I and AJ=J, giving A³=I. It is not I. Thus even the same order, rank and regularity can hide completely different binary clocks. The underlying additive group of the field F₂₇ has exponent three; the group Z/27 and this elliptic subgroup are cyclic of exponent 27. Same cardinality cannot turn one addition into the other.

## One precise Pythagorean distinction

There is no nondegenerate integer right triangle with hypotenuse 27: reduction modulo 3 in a²+b²=c² when 3|c forces both legs divisible by 3, so iterating leaves hypotenuse 1. As a leg, 27 gives exactly (27,36,45), (27,120,123), (27,364,365), by the three distinct positive factor pairs of (c−b)(c+b)=27². Only the last is primitive. The archived 27-point Pythagorean box instead uses (20,21,29) as geometric input and gets 27 from the **number of sites**; it is not a right triangle with hypotenuse 27. Here the odd cycle appears in the cyclic group wrap, not in that rational bipartite box.

## Exact replay

```js
const N=27, M=(1n<<27n)-1n;
function mul(a,b){
 let z=0n;
 for(let i=0;i<N;i++)if(b>>BigInt(i)&1n){
  z^=(a<<BigInt(i)&M)|(a>>BigInt(N-i));
 }
 return z;
}
function pow(a,n){let b=1n;for(;n;n>>=1){if(n&1)b=mul(b,a);a=mul(a,a);}return b;}
const T=(1n<<14n)-2n;
let order=2**18-1;
if(pow(T,order)!==1n)throw Error("bound");
for(const p of [3,7,19,73])while(order%p===0&&pow(T,order/p)===1n)order/=p;
let a=27, t=0,o=0,peak=a,below=0,full=0,fullfirst=0;
const word=[], odd=[];
while(a!==1){
 if(a%2){let b=3*a+1,h=0;while(!(b%2)){b/=2;h++;}odd.push([a,h,b]);}
 if(a%2){o++;peak=Math.max(peak,3*a+1);a=(3*a+1)/2;full+=2;}
 else{a/=2;full++;}
 t++;word.push(a);
 if(!below&&a<27){below=t;fullfirst=full;}
}

function elliptic(p,A,B){
 const m=a=>(a%p+p)%p;
 const V=[null];for(let x=0;x<p;x++)for(let y=0;y<p;y++)if(m(y*y-x*x*x-A*x-B)===0)V.push([x,y]);
 const inv=a=>{for(let j=1;j<p;j++)if(m(a*j)===1)return j;throw Error("inverse");};
 function add(x,y){
  if(!x)return y;if(!y)return x;
  if(x[0]===y[0]&&m(x[1]+y[1])===0)return null;
  const t=x[0]===y[0]?m((3*x[0]**2+A)*inv(2*x[1])):m((y[1]-x[1])*inv(y[0]-x[0]));
  const u=m(t*t-x[0]-y[0]);return [u,m(t*(x[0]-u)-x[1])];
 }
 function mult(x,n){let z=null;for(;n;n>>=1){if(n&1)z=add(z,x);x=add(x,x);}return z;}
 return {n:V.length,gens:V.filter(x=>mult(x,27)===null&&mult(x,9)!==null),mult};
}
const examples=[];
for(let p=5;p<=151;p++)if(!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(x=>p%x===0)){
 const z=elliptic(p,-6,6);if(z.gens.length)examples.push([p,z.n,z.gens.length,z.gens[0],z.mult(z.gens[0],3),z.mult(z.gens[0],9)]);
}

function rank2(A){
 const X=A.slice();let k=0;
 for(let j=0;j<27;j++){
  const r=X.findIndex((v,i)=>i>=k&&(v>>j&1));if(r<0)continue;
  [X[k],X[r]]=[X[r],X[k]];
  for(let i=k+1;i<X.length;i++)if(X[i]>>j&1)X[i]^=X[k];
  k++;
 }
 return k;
}
const mm=c=>rank2(Array.from({length:27},(_,a)=>Array.from({length:27},(_,b)=>b).reduce((s,b)=>s+Number(a*b%27===c)*2**b,0)));
const mRanks=Array.from({length:27},(_,c)=>mm(c));
if(mRanks.some((r,c)=>r!==(c===0?4:c%9===0?6:c%3===0?12:18)))throw Error("mask ranks");
const E=elliptic(47,-6,6),P=[10,10];
const im=[32,48,36,54].map(k=>new Set(Array.from({length:27},(_,j)=>JSON.stringify(E.mult(P,k*j)))).size);
if(E.n!==54 || E.mult(P,27)!==null||E.mult(P,9)===null||im.join()!=="27,9,3,1"||order!==13797)throw Error("dictionary");
for(let j=0;j<100;j++){
 let x=27+32*j;
 for(const y of [41+48*j,31+36*j,47+54*j]){
  x=3*x+1;while(x%2===0)x/=2;if(x!==y)throw Error("odd-cylinder check");
 }
}
console.log({t,o,peak,below,full,fullfirst,order,ellipticOrder:E.n,im,mRanks,triples:[1,3,9].map(d=>[27,(729/d-d)/2,(729/d+d)/2])});
```
