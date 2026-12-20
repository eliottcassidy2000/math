# Gilbreath: exact two-layer staircase area and a three-to-five frontier certificate

This returns to the user's two-staircase picture, extending the [disjoint input staircase obstruction](https://github.com/eliottcassidy2000/math/blob/902f52dbb90ef62d8dcb5fac3721a2c85462e525/research/gilbreath-disjoint-input-staircase-obstruction-and-wall-cuts.md), [Fermat's exact layer numbers](https://github.com/eliottcassidy2000/math/blob/ef572e465915894a46f390c176896697ebf66ea6/research/fermat_gilbreath_minimum_staircase_layers_20261213.md), and the [staircase tournament](https://github.com/eliottcassidy2000/math/blob/902f52dbb90ef62d8dcb5fac3721a2c85462e525/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-STAIRCASE-TOURNAMENT.md). We use x=1 for the half-gap 3 to 5, and t=0 for the half-gap row. Thus our x=22 at depth 7 is x=21 in the earlier zero-based chart. A cell is orange if A(t,x)>=2 in the normalized rows.

## A stronger target that actually has a bounded-overlap certificate

If every orange cell satisfies x>=3t, then there is a full-input staircase cover lying strictly in x>t with **at most two overlapping tiles at every cell**, for the entire infinite array. The conclusion is not just a finite observed layer count: it follows geometrically from the stronger roof, with no assumption about how many orange cells occur.

Proof: a causal interval of an orange cell is [x,x+t], hence its right endpoint is <=(4/3)x. Partition its left endpoint x into multiplicative bins [(3/2)^k,(3/2)^(k+1)). Within each nonempty bin take the hull of all its orange intervals, [a,b]. Integer endpoints and the finite bin lengths ensure boundedness even for the infinite array. Then b<2(3/2)^k<=2a, so the entire tile strictly avoids the unit roof. At a top site z any containing tile has (3/2)^k <= z < 2(3/2)^k. At most two distinct k can satisfy this, because (3/2)^2>2. Every deeper cell's ancestry contains a top site, so its overlap also at most two. This combines the failed disjoint-cover approach with the stronger roof rather than requiring either independence or an unrestricted overlapping cover.

More generally a source roof x>=c t with c>h>0 gives a finite-multiplicity cover under strict x>h t: use bin ratio beta=(1+1/h)/(1+1/c)>1. The maximum overlap is at most ceil(log(1+1/h)/log beta). In the triple-to-unit case this is exactly two. A cover under x>t excludes orange x=1 for t>=1; if a_0(1)<=1 then the entire even neighboring column stays binary. The leading ordinary difference starts at 1 from 2,3, so induction using |1−2b|=1 for b∈{0,1} proves Gilbreath **if** this stronger roof or such a certified cover can be established at all depths. No such infinite prime bound is claimed.

## Exact minimum area with at most two layers

For any finite set of orange cells (or any proved upper envelope of them), remove contained ancestry intervals; let the maximal intervals be [a_i,b_i], i=1,...,m, sorted by increasing a_i. Then b_i strictly increase as well. Any legal tile base contains a contiguous range of this antichain. An optimum cover may be taken as a partition of these intervals into consecutive groups. To prove this, remove any tile contained in another, order the remaining bases by left and right endpoint, assign each maximal interval to its earliest covering tile, and shrink each tile to the hull of its assigned group (omit empties). Assignments are monotone since the tile endpoints and maximal interval endpoints increase. Shrinking cannot increase area or pointwise overlap, nor violate a roof of the form a>=c(b-a) or a>c(b-a).

The hull of group i,...,j is [a_i,b_j], with area T_(b_j-a_i+1). Unrestricted minimum area obeys the elementary partition DP over feasible hulls. For a disjoint cover require a_i>b_(i-1) whenever i>1. For a two-layer cover there is one additional local test: for each internal group i,...,j, with i>1,j<m, require
    a_(j+1)>b_(i-1).
Indeed three group hulls overlap iff the first right endpoint reaches the third left endpoint. Both endpoints in this test are determined by the middle group and the antichain; no additional state is needed. Thus in O(m²) operations the same DP gives the exact *minimum total area under the overlap bound two*, with backpointers. This is stronger than a layer-count witness alone, and does not assume the unrestricted minimum-area cover can be colored with two layers.

For actual consecutive primes from 3, using N initial half-gaps and all cells through depth 16, strict unit roof:
```
N       disjoint min     2-layer min    unrestricted min
40      153              132            132
166     4174             1198           1198
500     impossible       5371           5344
1000    impossible       12250          12196
```
The unrestricted optimum found at N=500 and 1000 uses three overlapping tiles; the bounded optimum therefore pays a small but real extra area for the desired information constraint. The triple roof by itself still needs four layers at x=25, because intervals [22,29], [23,30], [24,31], [25,33] all share that site and even consecutive pairs cannot be merged at slope 3. This is the earlier four-layer obstruction in the shifted index. The geometric theorem explains universally why a relaxed unit roof can repair that obstruction with two layers rather than four.

## The three-to-five moving-frontier register

There is also an exact replacement for monitoring all orange cells. Fix integer c>=1 and let the desired roof be A(t,x)<=1 whenever x<c t. At a time t when the roof is already true, all child sites x<ct-1 have both parents binary, hence stay binary. The only additional tests needed to establish the roof at t+1 are the c+1 adjacent differences of the same c+2-entry word
    (A(t,c t-1), A(t,c t), ..., A(t,c t+c)).
The roof continues iff that word is 1-Lipschitz (adjacent absolute differences <=1), with the leftmost value already binary. At the finite initial or right boundary, omit nonexistent positions and check the existing children. This is an exact causally sufficient test, not a count of orange cells. The c=1 weak unit roof has three entries and 13 allowed nonnegative integer words starting at 0 or1; c=3 has five entries and 96 allowed words. These counts follow from nonnegative walk steps -1,0,1 (Motzkin meanders). The strong triple roof also yields the strict unit roof after checking the first two rows.

In the true prime array from primes <=100000 and depths 0..2000, the c=1 moving word realizes all eight binary triples and none of the five other legal words. The c=3 word realizes all 32 binary quintuples, and precisely two additional nonbinary words: at t=7 it is (0,1,2,3,4), and at t=8 it is (1,1,2,1,0). Both are legal 1-Lipschitz words. No tested crossing occurs. This explains why a binary-only frontier rule would falsely reject the real prime picture, whereas the five-entry Motzkin register restores exactly what is needed for those crossings. The next stronger target is to prove the moving five-tuple condition using actual prime adjacency plus the [parity-toll upper envelope](https://github.com/eliottcassidy2000/math/blob/902f52dbb90ef62d8dcb5fac3721a2c85462e525/research/gilbreath-staircase-parity-toll-certificate.md), not to assume that the observed list exhausts infinite depth.

## Replay

```js
function primes(n){let a=new Uint8Array(n+1),P=[];for(let i=2;i<=n;i++)if(!a[i]){P.push(i);if(i*i<=n)for(let j=i*i;j<=n;j+=i)a[j]=1}return P}
let P=primes(100000);
function orange(N,T){let A=P.slice(2,N+2).map((x,i)=>(x-P[i+1])/2),I=[];for(let t=0;t<=T;t++){for(let i=0;i<A.length;i++)if(A[i]>=2)I.push([i+1,i+1+t,t,A[i]]);A=A.slice(1).map((v,i)=>Math.abs(v-A[i]))}return I}
function opt(I,slope,cap,strict){let H=[],r=0;for(let x of I.slice().sort((a,b)=>a[0]-b[0]||b[1]-a[1]))if(x[1]>r){H.push(x);r=x[1]}let F=Array(H.length+1).fill(Infinity);F[0]=0;for(let j=1;j<=H.length;j++)for(let i=j-1;i>=0;i--){let a=H[i][0],b=H[j-1][1];if(strict?a<=slope*(b-a):a<slope*(b-a))break;if(cap===1&&i>0&&a<=H[i-1][1])continue;if(cap===2&&i>0&&j<H.length&&H[j][0]<=H[i-1][1])continue;let k=b-a+1;F[j]=Math.min(F[j],F[i]+k*(k+1)/2)}return F.at(-1)}
for(let [N,c1,c2,free] of [[40,153,132,132],[166,4174,1198,1198],[500,Infinity,5371,5344],[1000,Infinity,12250,12196]]){let I=orange(N,16);if(opt(I,1,1,true)!==c1||opt(I,1,2,true)!==c2||opt(I,1,0,true)!==free)throw Error("cover")}
let A=P.slice(2).map((x,i)=>(x-P[i+1])/2),seen={1:new Set(),3:new Set()},non=[];
for(let t=0;t<=2000;t++){for(let c of [1,3]){let x=c*t-1;if(x>=1&&x+c+1<=A.length){let V=A.slice(x-1,x+c+1);seen[c].add(V.join(""));if(V[0]>1||V.slice(1).some((a,i)=>Math.abs(a-V[i])>1))throw Error("wall");if(V.some(v=>v>1))non.push([c,t,V.join("")]);}}A=A.slice(1).map((v,i)=>Math.abs(v-A[i]))}
if(seen[1].size!==8||seen[3].size!==34||non.map(x=>x.join()).join("/")!=="3,7,01234/3,8,11210")throw Error("frontier");
```

Additional archive connections: [Motzkin skipped-prime aperture](https://github.com/eliottcassidy2000/math/commit/ecdf3857c58bec30c4af1eb608643f13cc1de5c4) supplied the right nonnegative walk alphabet; [ordered tournament triangle padding](https://github.com/eliottcassidy2000/math/commit/2e916eb00f3046d43178e716aa5b51cde1d7b7af) keeps containment and named padding separate; [square-sum and knight seams](https://github.com/eliottcassidy2000/math/blob/ef572e465915894a46f390c176896697ebf66ea6/research/gilbreath-disjoint-staircase-seams-and-knight-boundary.md) show that sharing ports must be priced rather than ignored. Here the two-layer DP prices it exactly, and the frontier word keeps the comparison values that the color-only cover misses.
