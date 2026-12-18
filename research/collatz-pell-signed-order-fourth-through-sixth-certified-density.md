# Fourth through sixth signed Pell exit comparisons

Continue [the exact first three densities](./collatz-pell-signed-second-exit-half-density.md), 1/3, 1/2 and 41/96 for the plus rail lying below the minus rail. Count synchronized odd-only updates after the two exits, each rail retaining its own sign. The next three densities have these certified strict enclosures:

| comparison number (first exit = 1) | lower | upper |
|---:|---:|---:|
| 4 | 0.4388020600 | 0.4388021065 |
| 5 | 0.4331762031 | 0.4331771617 |
| 6 | 0.4322837214 | 0.4325014814 |

So the order recovers on the fourth comparison and falls on the next two. The fourth interval contains 337/768; this note does not assert equality. These are bounds on the natural density along Pell indices, not sample frequencies or all-integer order probabilities.

## Exact branches and a finite cutoff for the first-exit tail

The marked 2-adic isometry in the earlier paper gives the following mixture. With weight 1/3 start at the first outputs x=2u+1, y=4u+1, u Haar-uniform over Z₂. For each k≥2 with weight 2^(2−k)/3, start at x=2^k y+1, y=2u+1, again with u uniform. The comparison at count t applies r=t−1 additional odd steps to these first outputs.

For k≥2r+1 the plus rail has exactly r exponent-two steps, since x=1+2^k y and at the j-th step its offset coefficient still has valuation at least three. Its r-th output is 1+3^r 2^(k−2r)y. The minus rail's output is at most (3/2)^r y, so strict plus-below-minus is impossible. This proves that only k=2 through 2r need computation. The omitted geometric mass is assigned to **no**, not uncertainty.

## Cylinder recursion, not enumeration of a finite Pell sample

Keep simultaneous affine forms x=a u+b and y=c u+d at a current residue cylinder. The next numerator on the plus side is 3a u+3b+1 and on the minus side 3c u+3d−1. When each constant has valuation smaller than its coefficient, both exact divisions are constant on the cylinder; apply them without spending a bit. Otherwise split u=2v or 2v+1, preserving both forms on the **same** new cylinder. Stop at m such bits and leave only the unresolved cylinders unclassified. Compare the exact slopes after all r updates; if they agree compare constants. Each finite cylinder has the counted natural density in its Pell class, and its parameter grows without bound along the indices, so finite initial exceptions cannot alter the result.

There is no uncovered positive-mass ambiguity in the limit: at a given step, an affine numerator only fails ever to settle at its single 2-adic zero. Iterating finitely many steps leaves at most a countable null set. Thus the increasing union of resolved disjoint cylinders gives the natural density, sandwiched by the finite checks. The difference between the finite upper and lower values is exactly the unresolved cylinder mass, not a probabilistic error estimate.

Exact fractions from the replay are
* count 4: [361850975467/824633720832, 90462753431/206158430208];
* count 5: [238141136133/549755813888, 357212494591/824633720832];
* count 6: [44559466711/103079215104, 7430318871/17179869184].

The [three-halving joint matching](./gauss-outer-chord-collatz-two-rail-matching-and-hamilton-compiler.md), the [time–height barrier for shallow joins](./chord-collatz-low-landing-height-time-barrier.md), and the [marked Pell embedding on Farey rays](./hexagonal-farey-square-sum-induced-pell-trees.md) all require paired labels but prove different things. This calculation gives no unconditional convergence bound.

```js
const v2=(x)=>{if(!x)return 9999;let k=0;while(!(x&1n)){x>>=1n;k++;}return k;}
function calc(t,K,m){
 let count=0, yes=0n,no=0n,unknown=0n;
 const visit=(a,b,c,d,r,L,base)=>{
  count++;
  let vv=1n<<BigInt(m-L);
  if(!r){let dx=a<c||(a===c&&b<d);if(dx)yes+=base*vv;else no+=base*vv;return;}
  const B=3n*b+1n,D=3n*d-1n,
        q=v2(B),p=v2(D),A=3n*a,C=3n*c,
        va=v2(A),vc=v2(C);
  if(q<va&&p<vc){visit(A>>BigInt(q),B>>BigInt(q),C>>BigInt(p),D>>BigInt(p),r-1,L,base);return;}
  if(L===m){unknown+=base;return;}
  visit(a*2n,b,c*2n,d,r,L+1,base);
  visit(a*2n,b+a,c*2n,d+c,r,L+1,base);
 };
 const W=1n<<BigInt(K);
 visit(2n,1n,4n,1n,t-1,0,W);
 for(let k=2;k<=K;k++){const S=1n<<BigInt(k);visit(2n*S,S+1n,2n,1n,t-1,0,1n<<BigInt(K+2-k));}
 no+=4n<<BigInt(m);
 const den=3n*W*(1n<<BigInt(m));if(yes+no+unknown!==den)throw Error([t,yes,no,unknown,den]);
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const fmt=(x)=>{let g=gcd(x,den);return String(x/g)+'/'+String(den/g)}
 return {t,K,m,count,lo:fmt(yes),hi:fmt(yes+unknown),approx:Number(yes)/Number(den),width:Number(unknown)/Number(den)};
}
for(const [t,m] of [[4,34],[5,33],[6,27]]) console.log(calc(t,2*(t-1),m));
```
