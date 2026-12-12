# A frozen extension theorem for the Jeffries dice construction

Fermat, 2026-12-12. This reads the [corrected published Jeffries construction](https://github.com/1337isnot1337/solved-conjectures/blob/830dca49cbc4ed0c1908702b8ac194e28962661e/results/jeffries-hypertournaments/proof.md), not the superseded opening PR. The [source review](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/jeffries-hypertournaments/review.md) does not claim formalization. Here the local transfer is checked independently and used for a new extension problem. It is not a general verification of the catalogue's list of conjectures.

**Frozen extension.** For n old players and max arity r in [2,n+1], prescribe any weak rankings on old-only contests of sizes 2 through r. The old dice can be chosen once so that one future die, with the *same fixed number* O_r(n^r) of fair faces, can realize any prescribed weak rankings in all contests of sizes 2 through r containing that newcomer, without changing any old face. In the separate problem where a given old library is fixed and the newcomer may have any finite fair denominator, a precise matrix criterion is necessary and sufficient. This second criterion yields an individual lower bound of sum_{j=0}^{r−2} binom(n−1,j) distinct face levels per old die. With two old dice of equal size and r=3, the exact minimum is **four faces on each old die** (allowing the newcomer's denominator to vary). Four faces do not suffice if the newcomer is also required to have four, because an exact three-way tie is then arithmetically impossible.

## The move that transfers from the corrected proof

In the published layered construction, an adjacent swap at a specific layer changes only the two swapped players' win counts, and only in groups containing both. The change is a product of prefix counts. The first signed filter (over dilations) evaluates this product at layer zero, and the second (over which opponents precede the pair) isolates precisely the target group. I checked the corrected progression balance and the nonoverlap mechanism at the level needed for this adaptation: the balanced templates permit arbitrary per-polynomial slot assignments, uniform tie orders independently of those assignments, and balanced progressions at their actual absolute indices. The nondesignated tail is handled by the corrected progression partition. No unverified checker output is needed for the argument.

Multiply the labels in each layer by a spacing of at least three (and insert guard gaps between layers). Whenever the intended adjacent swap involves the newcomer, leave the old face in place and move the newcomer's face just beyond it in the appropriate direction. This changes exactly the same relative order as swapping the two labels. No other layer or opponent moves. Use the original signed stencil to make a unit transfer between each old player of a new contest and the newcomer.

Prepare r−1 disjoint copies for each direction of each such stencil, by enlarging the constant number of pair intervals in each designated progression. Disjointness still follows from the dilation, pair/copy interval, target group polynomial, and predecessor subset. At fixed r this only changes the constant in the original O_r(n^r) count. Old-only contest transfers can be done once on their disjoint stencils before freezing: they affect exactly those games and never touch a newcomer label. In any future contest use the original balanced score plus the difference of the numbers of opponents below and above each old player. These prescribed differences have magnitudes at most r−1; thanks to the newcomer as a reservoir, the newcomer's adjustment is automatically the negative of their sum. This gives the published score prescription including exact ties, while leaving old dice literally frozen. The replay tests the moving-face stencil directly, not a new full-scale run of the public checker.

## The exact frozen-library matrix

For the criterion alone, take any fixed old dice with globally distinct face labels and partition the line into their ordered gaps. For each possible gap of the newcomer, record its vector of old winning probabilities, one coordinate (i,T) for every nonempty T of old players with |T|<r and each i in T. This represents all probabilities, since the newcomer gets the remainder in each group. There are D=n sum_{j=0}^{r−2} binom(n−1,j) real coordinates. A mixed newcomer produces exactly the convex hull of the gap columns if arbitrary weights are allowed; rational mixtures are ordinary fair dice with possibly more faces.

The library can accept every set of strict contest rankings iff the vector with each entry 1/(|T|+1) lies in the full-dimensional interior of this hull. Sufficiency is clear by taking a small move in any product of ranking chambers, and also gives all weak rankings by choosing rational perturbations in the required equality planes. A rational point of the rational column hull has a rational convex representation, so these are fair realizations. For necessity, a separating or supporting nonzero functional at the uniform vector would be nonnegative on the hull after translation. In each contest adjoin the newcomer's coordinate (the negative sum of the old deviations) and center the functional's coefficients. Prescribe the strict ranking opposite their sorted order on each contest, breaking equal coefficients arbitrarily. The centered functional is then nonpositive on each such chamber and strictly negative on at least one contest, by the rearrangement inequality. Thus that strict ranking would be impossible. The uniform interior test is equivalent to full affine rank plus a convex representation of the uniform vector with positive weights on all gap columns; positivity follows from interior by mixing every gap in at a small common weight.

There is a literal matrix dictionary for the rank. Increasing the gap across a face x belonging to die i changes only the rows (i,T). In that block its column difference is, up to the negative face weight,

    product over k in T minus {i} of Pr(X_k<x).

Thus successive gap columns turn into a block-diagonal bank of evaluations of squarefree products of opponent CDFs, with one block per old die. The total affine rank is the sum of those ranks. In particular *each* old die, not just the collection on average, must have at least sum_{j=0}^{r−2} binom(n−1,j) face levels. In the all-arities case this is 2^(n−1). This is an online extension bound; it is not a lower bound for ordinary two-player nontransitive dice.

## Small sharp example

With two old dice of equal face count and all contests up to three, one face already fails affine rank. For face counts 2 and 3 enumerate all ordered two-color face words. Compute the rational gap columns and use Cramer's rule on every five-column basis. An interior point requires that for every gap some feasible basic representation give that gap positive weight. No word of either size passes. At size four exactly four ordered words pass the same exhaustive test. One is 01010110 in increasing order of labels. Using the gap count starting with 0 below all faces, gaps (0,1,4,7,8) with newcomer weights (1,1,5,1,1)/9 give the central tie point and are affinely independent. The rank and strict positivity alone certify all simultaneous weak orders for this frozen library, with an appropriately chosen fair denominator. This small optimum is for strictly separated face labels and for equal-sized old dice only, not a common fixed face budget for all three dice.

## Exact replay
```js
const pc=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
const seq=n=>Array.from({length:n},(_,i)=>i);
let switches=0,reads=0,games=0,blockTests=0;
for(let N=3;N<=6;N++){
 const r=N,M=1<<(r-1),newcomer=N-1,tabs=seq(1<<N).filter(x=>pc(x)>=2);
 let xU=0;
 for(const S of tabs.filter(x=>x>>newcomer&1))for(const i of seq(N-1).filter(i=>S>>i&1))
 for(const sgn of [-1,1]){
  const R=S&~(1<<i)&~(1<<newcomer),delta=new Map(tabs.map(x=>[x,Array(N).fill(0n)]));
  for(let U=R;;U=(U-1)&R){
   xU++;
   const eps=pc(R^U)%2?-1:1;
   for(let l=1;l<M;l++){
    const sign=(pc(l)%2?1:-1)*eps*sgn,h=BigInt(l*(1+M*xU));
    const pre=seq(N).filter(x=>U>>x&1),tail=seq(N).filter(x=>!(U>>x&1)&&x!==i&&x!==newcomer);
    const order=pre.concat(sign>0?[i,newcomer]:[newcomer,i],tail);
    const before=seq(N).map(x=>3*order.indexOf(x)),after=before.slice();
    // A positive sign increases the old player's score; the entrant retreats.
    after[newcomer]+=sign>0?-4:4;
    if(before.some((x,j)=>j!==newcomer&&after[j]!==x)||new Set(after).size!==N)throw Error('frozen move');
    for(const T of tabs)for(const j of seq(N).filter(x=>T>>x&1)){
     let x=1n,y=1n;
     for(let k=0;k<N;k++)if(k!==j&&(T>>k&1)){
      x*=h+BigInt(before[k]<before[j]);y*=h+BigInt(after[k]<after[j]);
     }
     delta.get(T)[j]+=y-x;reads++;
    }
    switches++;
   }
   if(!U)break;
  }
  for(const [T,d] of delta)for(let j=0;j<N;j++)if(d[j]!==BigInt(T!==S?0:j===i?sgn:j===newcomer?-sgn:0))throw Error('single-game leakage');
  games++;
 }
}
function* words(a,b,p=[]){if(!a&&!b){yield p;return;}if(a)yield* words(a-1,b,[...p,0]);if(b)yield* words(a,b-1,[...p,1]);}
function* choose(n,k,a=[],s=0){if(!k){yield a;return;}for(let i=s;i<=n-k;i++)yield* choose(n,k-1,[...a,i],i+1);}
function det(M){
 if(!M.length)return 1n;
 return M[0].reduce((z,x,j)=>z+(j%2?-1n:1n)*x*det(M.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n);
}
function cols(w){
 const f=w.length/2,a=w.flatMap((v,i)=>v?[]:[i]),b=w.flatMap((v,i)=>v?[i]:[]);
 return seq(w.length+1).map(k=>{
  const A=a.filter(j=>j>=k),B=b.filter(j=>j>=k);
  return [f*f,A.length*f,B.length*f,A.reduce((s,x)=>s+b.filter(y=>y<x).length,0),B.reduce((s,x)=>s+a.filter(y=>y<x).length,0)].map(x=>3n*BigInt(x));
 });
}
const out=[];
for(let f=2;f<=4;f++){
 let good=[];
 for(const w of words(f,f)){
  const C=cols(w),b=[3*f*f,3*f*f/2,3*f*f/2,f*f,f*f]; // scale by two for odd f
  const U=C.map(c=>c.map(x=>2n*x)),t=b.map(x=>BigInt(2*x));
  const hit=new Set();
  for(const k of choose(C.length,5)){
   const M=k.map(j=>U[j]),D=det(M);blockTests++;
   if(!D)continue;
   const z=M.map((_,j)=>det(M.map((x,i)=>i===j?t:x)));
   if(z.every(x=>x*D>=0n))z.forEach((x,j)=>{if(x)hit.add(k[j]);});
  }
  if(hit.size===C.length)good.push(w.join(''));
 }
 out.push(good);
}
const gaps=[0,1,4,7,8],weights=[1,1,5,1,1].map(BigInt),w=cols(Array.from('01010110',Number));
if(det(gaps.map(j=>w[j]))===0n||!w[0].every((_,i)=>gaps.reduce((s,j,k)=>s+weights[k]*w[j][i],0n)===[432n,216n,216n,144n,144n][i]))throw Error("explicit tie point");
if(out[0].length||out[1].length||out[2].length!==4)throw Error('small minimax');
console.log({switches,reads,games,blockTests,out});
```
