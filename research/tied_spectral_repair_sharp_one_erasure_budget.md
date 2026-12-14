# Sharp fixed-mark repair after one erasure

After the full labeled uniform spectral atlas of an n×n **binary** matrix is known, take fixed extra individual entry reads. If one entry answer may be erased at a known address, the exact worst-case number of fixed reads needed is
```
4                              n=2;
2n − floor((n+2)/3)            n≥3.
```
For n=1 the atlas itself suffices. With adaptation and permission to retry an erased address, the sharp worst-case budget is n+1 for n≥2. This extends the [fault-free component criterion and budget](https://github.com/eliottcassidy2000/math/commit/c0a6cf6d95e5967c6fd4a59298548d0b94129ae7), using the [complete binary spectral fibers](https://github.com/eliottcassidy2000/math/commit/b57c3779932823088e81367b4cf76e02fe1ed009). The marks are individual binary entries, not whole matchings, and the spectral atlas is assumed intact.

## Balanced cuts and same-side pairs

Represent a fixed bank by edges of a bipartite graph G on all n row and n column vertices. The exact minimum Hamming distance attained by distinct matrices sharing the spectral atlas is the minimum of:
- degree sums of two distinct rows, or of two distinct columns;
- the edge boundary of a nonempty proper vertex set containing equally many rows and columns.

Here the minimum is over pairs with identical atlases before observing the chosen marks, not just over one particular atlas fiber. Indeed row-only or column-only ambiguity changes at least two complete same-side vertices. Every two-rectangle difference is the boundary of a balanced set. Conversely an exchange of one full row (or column) realizes any same-side pair, and comparing a board of full rows to a board of full columns realizes every balanced cut. These witnesses are in identical spectral fibers. Thus for a fixed bank with e known erasures and l wrong answers the exact criterion is that both kinds of cuts have size at least e+2l+1. In the one-erasure case this says that after deleting any one marked edge the noiseless graph criterion must still hold.

## Lower bound: every tree component consumes two imbalance units

If G has an isolated row, every column must have degree at least two: an isolated column already violates the balanced-set criterion, and a degree-one column can become isolated with a single erasure. The pair of opposite isolated vertices would form a proper balanced set for n≥2. Hence an isolated row or column forces at least 2n marks. It remains to consider graphs without isolates.

Let k count the components and t the tree components. There are at least 2n−t edges, since each non-tree component has an extra edge beyond a spanning tree. For k=1, t≤1 is already enough for the desired lower bound. For k≥2, each component has nonzero imbalance (rows minus columns), their sum is zero, and there is no proper balanced union. Write S for the sum of the positive imbalances, equal to the sum of absolute negative imbalances. Since every component contains both colors, n≥S+k.

A tree component has a leaf in its majority color: otherwise the sum of degrees on that side would exceed the total number of tree edges. Its absolute imbalance must be at least two, since a majority leaf erased from a component of imbalance ±1 would leave a balanced component. Split the trees by majority color and take the successive nonempty prefix sums of their absolute imbalances in each color, ignoring other components. In a given color the prefix sums are spaced by at least two. Across the two colors coincident prefixes are forbidden except if both equal S. Prefix sums at distance one are forbidden too: erase the edge of a majority leaf in a tree belonging to the larger prefix and leave its new isolated vertex out of that union. The remaining components of that prefix balance the smaller opposite prefix, a nonempty proper union because the omitted leaf is outside. Thus the two lists give at least t−1 distinct values in [2,S], spaced by at least two. Consequently S≥2(t−1) and n≥3t−2. This proves t≤floor((n+2)/3) and the stated edge bound.

## Attaining graphs

For n≥4 let h=floor((n−1)/3) and write n=3h+1+j with j=0,1,2. Use h positive star components with one column each: their row surpluses are 2 except that one has surplus 2+j. Add one negative star with one row and column surplus S=2h+j. Both sides have n vertices. The forest has h+1 components and hence exactly 2n−h−1 marks.

Deleting an edge in a positive star splits its surplus into two positive integers and creates just one isolate. The sole negative component cannot balance a proper union. Deleting an edge in the negative star instead splits its surplus into 1 and S−1. No positive subset can sum to 1 (every positive component has surplus at least two), or to S−1 (its complement would sum to 1). Thus no erasure destroys repair. At n=3 use the two opposite-center stars joined by their common center edge, a tree of five edges; removing the center edge splits into imbalances +1 and −1, and removing a leaf edge also gives unequal components. At n=2 the complete four-edge graph works. Any three-edge graph is contained in a length-three path, whose middle edge separates two balanced components, so three cannot work.

For adaptive reads with one erasure, retry once and continue the known noiseless n-read strategy. Conversely an adversary erases the first answer, leaving the full noiseless n-read challenge; this proves n+1 under the stated retry convention.

## Replay

Exhaust all graph sizes up to the first feasible bank at order 2 through 4; also check the construction through order 9 by the exact cut criterion. Unlike the proof, the replay enumerates balanced vertex cuts.

```js
function certify(n,E,target){
 let R=Array(n).fill(0),C=Array(n).fill(0),g=Array(n).fill(0);
 for(const [i,j] of E){R[i]++;C[j]++;g[i]|=1<<j;}
 R.sort((a,b)=>a-b);C.sort((a,b)=>a-b);if(Math.min(R[0]+R[1],C[0]+C[1])<target)return false;
 const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s;};const nmax=(1<<n)-1;
 for(let A=1;A<nmax;A++)if(pop(A)<=n/2)for(let B=1;B<nmax;B++)if(pop(A)===pop(B)){
  let cnt=0;for(let i=0;i<n;i++)cnt+=pop(g[i]&((A>>i&1)?nmax^B:B));if(cnt<target)return false;
 }
 return true;
}
function run(n,t){const V=Array.from({length:n*n},(_,i)=>[Math.floor(i/n),i%n]),a=[];for(let m=t;m<=n*t+2;m++){
 let found=0,one;
 function go(j){if(found)return;if(a.length===m){if(certify(n,a,t)){found++;one=a.slice();}return;}for(let i=j;i<=V.length-(m-a.length);i++){a.push(V[i]);go(i+1);a.pop();if(found)return;}}
 go(0);if(found)return [n,t,m,one];}
}
if([2,3,4].map(n=>run(n,2)[2]).join()!=="4,5,6")throw Error("minimum");
function make(n){
 if(n===2)return [[0,0],[0,1],[1,0],[1,1]];
 if(n===3)return [[0,0],[0,1],[0,2],[1,0],[2,0]];
 const h=Math.floor((n-1)/3),j=n-3*h-1,E=[];let row=0;
 for(let c=0;c<h;c++)for(let k=0;k<3+(c===0?j:0);k++)E.push([row++,c]);
 for(let c=h;c<n;c++)E.push([n-1,c]);return E;
}
for(let n=2;n<=9;n++){
 const E=make(n),k=n===2?4:2*n-Math.floor((n+2)/3);
 if(E.length!==k||!certify(n,E,2))throw Error("construction "+n);
}
```
