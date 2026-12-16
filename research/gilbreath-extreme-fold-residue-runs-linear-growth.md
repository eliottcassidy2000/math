# Exact Gilbreath extreme sets grow only linearly in the number of folds

The [shared-boundary endpoint rule](https://github.com/eliottcassidy2000/math/blob/01ffdc650fbbfcd3b34831599aa5a52599ac5d4b/research/collatz-gilbreath-shared-boundary-exact-suffix-and-extreme-transfers.md) represents an extreme input as a union of step-m progressions and keeps holes inside the residue classes. Its direct piece estimate is exponential. There is a sharp additive estimate instead. The [prime-window atlas note](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/actual-prime-coarse-sweeps-and-odd-modular-margin.md) is a reason to keep exact same-phase bounds rather than replacing a modular margin by an interval.

Let K_m(A) denote the number of maximal consecutive step-m runs of a finite set A of integers, counted separately in each residue. For an integer center c put F_c(A)={|a−c|:a∈A}. Then

    K_m(F_c(A)) ≤ K_m(A) + floor((m−1)/2).

Therefore s folds on one fixed shared interior and phase produce at most K_m(A)+s floor((m−1)/2) pieces. In particular the mod-15 exact endpoint representation spends at most seven new runs per fold, and the parity-only representation never gains runs. No within-residue hole is filled.

## Proof

Cut each source run at c and reflect the lower half. A residue class supplies at most one split, because its maximal runs have disjoint ordered spans. Write a split's residue relative to c as r. Its two image runs start at the least nonnegative representatives of r and −r: both halves reach the last or first source point on their side of c. If r=−r mod m, they begin at the same point and merge, canceling the split. If two distinct complementary source residues r and −r both split, each output residue has two image runs with a common first point. Merging cancels both splits. Thus only a two-element reflection orbit with exactly one split contributes at most one net new run. There are floor((m−1)/2) such orbits. Cuts through a point can include that point in both pieces without changing the union; the same argument applies.

The constant is sharp for one fold: take c=m and the two-point source runs {r,r+m} for r=1,…,floor((m−1)/2). Their images are the distinct singleton runs r and m−r, in different residues. The linear upper bound need not be attained at every step from a single run; the binary and multi-fold fixtures below distinguish these claims.

For implementation keep ordered runs by residue. A fold sends each into a direct part and a reflected part; the direct sublist retains its order and the reflected sublist reverses it. Each new residue receives at most two sorted lists, which can be merged without a global sort. The total cost over s folds is O(s K_m(A)+m s²) piece operations with residue buckets, independent of the numerical width of the input boxes. Conditioning on a shared wheel phase still comes before this step; it does not permit combining endpoints from different phases. This tightens the exact local representation, not the prime gap estimates or the Gilbreath conjecture.

## Replay

```js


const mod=(x,m)=>(x%m+m)%m;
function convexPieces(A,t,m) {
 const R=[];
 for(const [a,b] of A){
  const lo=Math.min(b,a+m*Math.floor((t-a)/m));
  if(lo>=a)R.push([t-lo,t-a]);
  const hi=Math.max(a,a+m*Math.ceil((t-a)/m));
  if(hi<=b)R.push([hi-t,b-t]);
 }
 R.sort((u,v)=>u[0]%m-v[0]%m||u[0]-v[0]);
 const out=[];for(const [a,b] of R){
  const z=out.at(-1);
  if(z&&a%m===z[0]%m&&a<=z[1]+m)z[1]=Math.max(z[1],b);else out.push([a,b]);
 }
 return out;
}

function coeff(A,m){let n=0;for(const x of A)if(!A.has(x-m))n++;return n;}
function encode(A,m){let R=[];for(const x of A)if(!A.has(x-m)){let t=x;while(A.has(t+m))t+=m;R.push([x,t]);}return R;}
let n=0;
for(let m=1;m<=9;m++)for(let mask=0;mask<4096;mask++){
 const A=new Set(Array.from({length:12},(_,i)=>i).filter(i=>mask>>i&1)),P=encode(A,m);
 for(let c=0;c<=12;c++){
  const B=new Set([...A].map(x=>Math.abs(x-c))),F=convexPieces(P,c,m);
  if(F.length!==coeff(B,m)||F.length>P.length+Math.floor((m-1)/2))throw Error('piece ledger');
  for(const [a,b] of F)for(let x=a;x<=b;x+=m)if(!B.has(x))throw Error('filled a hole');
  if(F.reduce((t,[a,b])=>t+(b-a)/m+1,0)!==B.size)throw Error('image size');n++;
 }
}
for(let m=1;m<=100;m++){
 const d=Math.floor((m-1)/2),A=Array.from({length:d},(_,i)=>[i+1,m+i+1]);
 if(convexPieces(A,m,m).length!==2*d)throw Error('sharpness');
}
let R=[[1,181]],val=[];for(const c of [3,2,175,10,2,152,2,2]){R=convexPieces(R,c,3);val.push(R.length);}
if(val.join()!=="2,3,4,5,6,6,7,8")throw Error('multi-fold witness');
if(n!==479232)throw Error('audit count');

```
