# Comparison chains: the higher binary digits of the two-diagonal staircase

The [parity toll](https://github.com/eliottcassidy2000/math/commit/8dd8593a7355d954590f5319f6eb00bdfdf19125) keeps a single cheap geometric route. The [next-bit rule](https://github.com/eliottcassidy2000/math/commit/13b56928ffe2a0d6a1ac3cdddaf9809e5eb81158) instead keeps the odd comparisons on the no-carry paths. Both capture useful information, but **already modulo eight** the exact arithmetic can depend on a *pair* of nested comparisons, one of which all single-comparison tests discard. The following exact expansion explains why, and gives a weighted interval-DAG test for which bits can matter at any precision.

## Expand over nested marked intervals

Index cells by their original interval, with depth d equal to interval length minus one. Let b_v=1 when the signed left-minus-right difference at v is negative, so the absolute update multiplies that difference by 1−2b_v. Ties may take b_v=0. In the formal signed model allow the b_v to vary independently. Let Z(v) be the signed ordinary finite difference on v, with all comparison bits set to zero.

For nested interval cells u⊇v, let J(u,v) be the signed number of monotone paths from u down to v: the binomial coefficient for choosing the left-endpoint deletions, times (−1) to the number of those deletions. In disjoint coordinates set J=0. The path sign is constant because each route uses the same number of left deletions.

For root R, the coefficient of the monomial b_(v₁)…b_(v_l) is zero unless its cells form a nested chain R⊇v₁⊋v₂⊋…⊋v_l, and otherwise is exactly

    (−2)^l · J(R,v₁) · J(v₁,v₂) · … · J(v_(l−1),v_l) · Z(v_l).

The constant coefficient is Z(R). To prove this, unroll the signed update down all root-to-leaf paths, expand the factors 1−2b, then group paths by the chosen marked cells. The intermark segments count independently once their endpoints are fixed. After the last mark, the remaining signed path sum is Z. This does *not* assume the actual integer comparisons are independent. Substituting the comparisons made by a real triangle gives its literal apex.

Modulo 2^k, mark a chain only when its cost is below k: charge one for each mark, the binary valuation of each signed binomial link, and the valuation of Z at its last mark. Equivalently Kummer counts the carries separately on each segment, not just between its overall endpoints. At k=2 this is the single no-carry mark rule. At k=3 a pair can survive when its two segments have no carries even if their combined unmarked route does have carries.

There is an exact fixed comparison bank in the formal model, given top residues modulo 2^k: keep precisely the nodes lying on some chain of cost <k. The coefficients of a multilinear function on Boolean inputs are unique modulo 2^k by finite inclusion-exclusion. Hence a node in a surviving monomial can matter, while every other node is irrelevant. To find that bank, use a shortest marked path in the interval-containment DAG: an arc into a mark charges one plus its binomial valuation, and a terminal arc charges the valuation of Z. The minimum path through a node is the prefix minimum plus the suffix minimum. This prices exact observable dependence, not survival of a tall integer cell by a parity-only toll.

## A witness on consecutive primes

The following actual consecutive blocks have normalized gaps (gap/2−1)

    686837, 686843, 686863, 686879, 686891, 686893, 686897
      → [2,9,7,5,0,1] → depth-five apex 0;

    740897, 740903, 740923, 740939, 740951, 740969, 740989
      → [2,9,7,5,8,9] → depth-five apex 4.

Their top residues mod 8 agree. **All actual comparison bits agree except at cell (depth 1, column 3)**, using zero-based columns. From root (5,0) its signed path count is −4, so its singleton coefficient vanishes modulo eight no matter what its signed source difference is. In particular even observing *every* no-carry comparison, plus every surviving singleton coefficient, cannot tell these blocks apart. The changing bit is paired with the unchanged negated comparison at (2,2). The two segment counts are 3 and −1 and the final Z is 5, giving a surviving coefficient 4 mod 8. The exact chains recover the difference. This tests the genuinely overlapping information that a single-path cover loses, with a binary-versus-orange output on real interior prime cones. It does not test the proposed exterior staircase inequality.

## Replay

Directly compare the chain evaluation with arbitrary formal sign assignments through depth eight and precision six; separately check the two prime intervals by trial division, all their comparison bits, and the claimed pair.

```js
const ck=(x,m)=>{if(!x)throw Error(m)};
const C=(n,j)=>{let v=1;for(let i=1;i<=j;i++)v=v*(n-i+1)/i;return v;};
const J=([d,j],[e,k])=>k>=j&&k+e<=j+d?(-1)**(k-j)*C(d-e,k-j):0;
const D=(x,B)=>{const R=[x];while(R.at(-1).length>1)R.push(R.at(-1).slice(1).map((y,i)=>{
 const t=R.length,z=R.at(-1)[i]-y;return B===null?Math.abs(z):(B(t,i)?-z:z);
}));return R;};
const md=(x,k)=>((x%(1<<k))+(1<<k))%(1<<k);
const nodes=T=>Array.from({length:T},(_,i)=>T-i)
 .flatMap(d=>Array.from({length:T-d+1},(_,j)=>[d,j]));
function chains(x,B,k){
 const T=x.length-1,R=[T,0],Z=D(x,()=>false),V=nodes(T);
 function walk(u,b,c){
  let s=c*Z[u[0]][u[1]];
  if(!b)return s;
  for(const v of V)if((v[0]<u[0]||b===k-1&&v[0]===T)&&B(...v)){
   const w=J(u,v);if(w)s+=walk(v,b-1,-2*c*w);
  }
  return s;
 }
 return md(walk(R,k-1,1),k);
}
let seed=271;const rnd=n=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n;};
for(let T=1;T<=8;T++)for(let i=0;i<200;i++){
 const x=Array.from({length:T+1},()=>rnd(35)),S=nodes(T).map(()=>rnd(2));
 const V=nodes(T), map=new Map(V.map((u,i)=>[u.join(),S[i]])),B=(d,j)=>map.get([d,j].join());
 for(let k=1;k<=6;k++)ck(chains(x,B,k)===md(D(x,B)[T][0],k),"chain");
}
const W=[[686837,686843,686863,686879,686891,686893,686897],
         [740897,740903,740923,740939,740951,740969,740989]];
function isp(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
for(const w of W)ck(Array.from({length:w.at(-1)-w[0]+1},(_,i)=>w[0]+i).filter(isp).join()===w.join(),"consecutive primes");
const X=W.map(w=>w.slice(1).map((y,i)=>(y-w[i])/2-1));
const [A,B]=X.map(x=>D(x,null));
const bit=(T,d,j)=>+(T[d-1][j]<T[d-1][j+1]),Z=D(X[0],()=>false);
ck(X[0].every((x,i)=>md(x-X[1][i],3)===0)&&A[5][0]===0&&B[5][0]===4,"same residues, distinct apex");
const flip=nodes(5).filter(([d,j])=>bit(A,d,j)!==bit(B,d,j));ck(JSON.stringify(flip)==="[[1,3]]","unique comparison");
ck(J([5,0],[1,3])===-4&&J([5,0],[2,2])===3&&J([2,2],[1,3])===-1&&Z[1][3]===5,"carry split");

```
