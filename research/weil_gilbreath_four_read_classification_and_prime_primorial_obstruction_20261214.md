# Four-read folds: rigid stencils and a prime obstruction to long silent stretches

Ramanujan's [sharp sparse construction at every depth](https://github.com/eliottcassidy2000/math/blob/64d827cea680c365ce0ee128082c24e6f6928c95/research/ramanujan_gilbreath_exact_fold_sparsity_signed_lucas_all_depths.md) exhibits one signed Lucas stencil. At the depths with exactly two set bits, one can classify *all* minimum stencils and transport the prime run-packing obstruction directly to an actual deeper row. This covers a marked exceptional class of chambers, not every window on the real prime tape.

## All minimum stencils at depth r+s

Let r<s be powers of two. For an increasing tape with d=r+s, compute a sign expansion for the actual fold, choosing either sign at a tie. Its integer coefficient vector has odd entries exactly on the Lucas addresses {0,r,s,r+s}. The two endpoint coefficients are ±1 (each has a single path). Since the first sign on increasing labels is positive, a constant shift of the labels, or a small affine trend, is killed by the second signed difference and all later ones. Thus the coefficient row annihilates 1 and the label index, even when signs were assigned on ties. An assigned sign at a zero computes the value correctly, but is not a classical gradient there.

If the support is exactly four, these four addresses are the whole support. Normalize the first coefficient to +1. With final coefficient +1, the two moment equations give the unique rectangular row (1,−1,−1,1). With final coefficient −1, the middle coefficients are −(s+r)/(s−r) and its opposite. Writing s/r=2^j, integrality forces j=1. Therefore:
- for **separated bits**, s≥4r, only the rectangular stencil ±(X^r−1)(X^s−1) is possible;
- for adjacent bits s=2r, there is also the cubic row ±(X^r−1)^3.

Both rows occur strictly on integer increasing tapes in the adjacent case. For the cubic, start with increasing positive gaps (1,2,4) at depth 3. The doubling weave from Ramanujan's construction transports any existing strictly realized increasing stencil P(X) to P(X²): interleave a complementary copy of its positive gap tape with a separated scaled copy, then integrate the new gap tape. This gives the cubic at each depth 3·2^j. This classification makes no assertion that an actual consecutive-prime window is on a minimum chart.

## Prime packing on rectangular windows

Let p_i be actual consecutive primes and write `T_i = p_(i+r+s)−p_(i+r)−p_(i+s)+p_i`. For a separated-bit depth on a minimum sheet the output is exactly |T_i|. Use N consecutive starts with all required labels in [X,2X]. For a positive integer K with K+1<X, set P_K equal to the product of primes at most K+1. Then the number of starts with T_i≠0 is at least
```
 (N − K s − s X/P_K) / (K s + 1).
```
Take a nonnegative ceiling if useful. Proof: on a consecutive run of zero T, the s-step stride S_s(i)=p_(i+s)−p_i repeats every r steps. Because r divides s, a complete chunk of K s consecutive zero starts beginning at b forces p_b,p_(b+s),…,p_(b+Ks) to be an exact length K+1 arithmetic progression. Each prime ℓ≤K+1 must divide its stride, or one of these labels >ℓ would be divisible by ℓ. The chunk therefore spends at least K P_K units of physical prime span. Chunks within or between maximal matching runs have disjoint span interiors. If F starts mismatch, splitting all N−F zero starts into chunks and remainders loses fewer than K s starts per run, with at most F+1 runs. Summing physical spans ≤X proves the estimate. This is [Lagrange's primorial packing](https://github.com/eliottcassidy2000/abstract-structures/blob/0ae6210032928e4d13f122707cd6362b3f2ffb33/abstract-concepts/gilbreath-prime-rank-primorial-run-packing.md) on a stride rectangle rather than a repeated first-gap word.

Thus at least this many genuine starts are either **not** four-read on the chosen sign sheets, or have a nonzero deeper-row height. For a modulus q on the full height, at most 2rX/q starts can have a nonzero T_i divisible by q: T_i is also the difference of two r-step strides, and the total absolute cost of those differences is at most 2rX by counting the contributions of each physical prime gap. This is the same protected-cost argument as [stride variation](https://github.com/eliottcassidy2000/abstract-structures/blob/dacde178c2bc5372bb6e6310a048995abf381cff/abstract-concepts/prime-collar-stride-variation-price.md). Subtract 2rX/q from the displayed bound to certify actual starts either off the minimum sheet or nonzero mod q. For half-heights use modulus 2q in that subtraction. The result can be effective for a growing modulus; it does **not** exclude long runs for a fixed odd prime or one fixed bit. The cubic exception should not be included: vanishing of a third difference forces a quadratic along phases, not an arithmetic progression.

## Actual calibration and the remaining loss

On primes in [100000,200000] at d=5, there are 8,387 starts. Taking K=6 gives at least 259 mismatches before reading the labels individually; the direct rectangle mismatch count is 7,600. The canonical tie-to-positive sheet has 1,747 rectangular starts, 682 of them strict; 354 of the rectangular starts have height zero. At d=9 the same calculation with K=10 certifies 99 mismatches, and there are 7,620 directly. Only 55 windows are rectangular under this tie convention and **none** is both rectangular and strict. This is a concrete scope loss: sparse marks, though realizable at all these depths, do not license prime-wide inference. A strictly positive even cone above the first-gap row loses at least 2 from its maximum each further layer, so a strict depth-d window already needs a top gap at least 2d.

Archive directions used: signed Lucas retention on integer chambers, the residue-collar variation certificate, protected primorial packing across disjoint actual prime locations, and the [strict chart versus residue lift](https://github.com/eliottcassidy2000/abstract-structures/blob/b981f55b402cc4ecd40ed04b7b94a2f359dc8d43/abstract-concepts/strict-difference-lift-with-fixed-source-residues.md). The next needed ingredient is information on the *nonsparse* sign sheets or a fixed-modulus bound; none of the statements here resolves the wall at 2.

## Finite replay

Encode each coefficient polynomial as a balanced integer in base 2^38. Up to depth 33, the absolute sum of coefficients is at most 2^33, so the tested equalities of packed integers are exact equalities of polynomials. The tie convention is indicated in the recurrence.

```js
function sieve(N){const a=new Uint8Array(N+1),p=[]; for(let i=2;i<=N;i++)if(!a[i]){p.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)a[j]=1;}return p;}
const p=sieve(200000).filter(x=>x>=100000), depths=new Map([[3,[1,2]],[5,[1,4]],[6,[2,4]],[9,[1,8]],[10,[2,8]],[12,[4,8]],[17,[1,16]],[18,[2,16]],[20,[4,16]],[24,[8,16]],[33,[1,32]]]);
const B=38n, power=i=>1n<<(BigInt(i)*B);
let a=p.slice(),f=Array(a.length).fill(1n),good=new Uint8Array(a.length).fill(1),rows=[];
for(let d=1;d<=33;d++){
 for(let i=0;i<a.length-1;i++){
   const diff=a[i+1]-a[i],eq=(f[i+1]<<B)-f[i];
   a[i]=Math.abs(diff);f[i]=diff>=0?eq:-eq;good[i]=+(good[i]&&good[i+1]&&diff!==0);
 }
 a.pop();f.pop();good=good.slice(0,-1);
 if(!depths.has(d))continue;
 const [r,s]=depths.get(d),c=power(d)-power(s)-power(r)+1n,
 b=s===2*r?power(d)-3n*power(s)+3n*power(r)-1n:0n;
 let strict=0,rect=0,cub=0,rz=0,cz=0,rectS=0,cubS=0,change=0,run=0,best=0,first=[];
 for(let i=0;i<a.length;i++){
   const v=f[i],isR=v===c||v===-c,isC=b!==0n&&(v===b||v===-b);strict+=good[i];
   const z=p[i+d]+p[i]-p[i+r]-p[i+s];
   if(z!==0)change++;
   if(isR){rect++;rectS+=good[i];if(a[i]!==Math.abs(z))throw Error("rectangle");if(a[i]===0){rz++;run++;best=Math.max(best,run);if(first.length===0)first=[p[i],p[i+d]];}else run=0;}
   else run=0;
   if(isC){cub++;cubS+=good[i];if(a[i]===0)cz++;if(a[i]!==Math.abs(p[i+d]-3*p[i+s]+3*p[i+r]-p[i]))throw Error("cube");}
   if(s!==2*r&&z!==0&&isR&&a[i]===0)throw Error("guard");
 }
 rows.push({d,N:a.length,strict,rect,cub,rectS,cubS,rz,cz,change,best,first});
}
console.log(rows);
```
