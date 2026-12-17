# A signed append-only tournament register at minimum triangle deficit

Heraclitus’s [signed two-score board](https://github.com/eliottcassidy2000/math/blob/021ec5f9cc3e6cad999a7dd5924d7f270794e669/research/heraclitus-dedekind-signed-edit-distance-and-first-moment.md) reads the sign via distance to regular but uses two opposing large deviations. Neményi’s [one-score growing board](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md) attains the least possible triangle deficit at every prefix. Both features can coexist, with one new pair per event and no old arc changed.

Given any stream of signs and its partial sum d, start with a regular tournament on 2k+1 vertices, k≥1. There is an online induced-subtournament history whose two **unlabelled** readings at every step are
```
triangle deficit = |d|(|d|+1)/2 ;
edit distance to some regular tournament = |d| + 1_(d<0) min(k,|d|).
```
With k=1 the least triangle deficit gives the magnitude, and the edit read distinguishes the sign by exactly one. No declared marked vertex is needed to evaluate the two output statistics.

## Distance for any extremal one-score profile

Let a=|d|. An extremal board has a marked vertex of deviation d and a companions of opposite unit deviation. Call a companion bad when its connecting arc is not directed from a surplus to a deficit, and let b be their number. Then repair distance is exactly a+b.

By reversing all arcs it suffices to take d>0. At least a edits meet the marked vertex, and each of the b bad deficits must gain a win from a nonmarked vertex (its edge to the marked vertex already gives it a win). Each extra arc can make at most one of the bad deficits gain, so the distance is at least a+b. Flip the a−b good arcs first. The marked vertex now has deviation b and each bad companion still has deviation −1. For a bad companion v and mark u the difference in their degrees equals minus one plus the number of paths u→z→v minus the number of paths v→z→u. Thus v has at least b+2 forward paths. Their intermediates cannot be bad companions, all of which beat u. Greedily choose distinct intermediates, then reverse these b edge-disjoint two-edge paths. All scores are now centered and exactly a+b arcs were flipped. This is a special case of [Cauchy’s general matching metric](https://github.com/eliottcassidy2000/translations/blob/dd04fcfefc8459a012b6bbdf36655f51adc8522f/dirichlet-grh/distance-to-regular-tournament-metagraph.md), with a direct constructive proof.

## Keep some bad companions only on negative excursions

Mark u. Reserve its k initial out-neighbors and never charge any reserve on a positive excursion. For a new pair x→y prescribe the usual opposite contacts to the old vertices, with m+1 old vertices defeating x at current order 2m+1. Relative to the new center every old deviation stays fixed and the two new deviations begin at zero. To change u by e use one flip of the u–x arc in the direction e. There are two options:
* To charge a new good companion, flip only the u–x arc. The new companion x acquires −e and its arc to u is immediately useful for repair.
* To charge or discharge a particular old companion, prescribe its baseline contact to x opposite to u’s and flip both contacts. The old companion changes by −e and both new vertices stay centered. These are just one-in/one-out baseline prescriptions, always feasible.

On a negative outward step charge a free reserve if fewer than k reserves are already charged; otherwise charge a new good companion. A reserve beats the wrong way for repair, since u→reserve, and that old arc is fixed. On a positive outward step always use a new good companion. On any inward step discharge good companions before bad ones. The exceptional reserve count is therefore min(k,|d|) throughout a negative excursion, and at zero all reserves are again free. This proves the exact formulas.

The bound k on the correction surcharge along a *monotone negative run from the initial board* is sharp for any history of this extremal type with one pair per event: u loses to both newcomers on every negative step (it gains zero wins when its deviation drops by one). New vertices are thus never bad if later charged on that run. Only initial out-neighbors may be bad, and there are exactly k in a regular initial board. Reversing orientation gives the analogous bound on a monotone positive run. In particular the linearly growing surcharge of the rebuilt two-score carrier cannot be copied to this fixed-start, one-pair, minimum-triangle-profile history. Keeping one reserve is enough to recover sign jointly with the triangle read.

This recovers signs of whatever discrepancy stream is fed into the carrier, not a prime error bound. Its first-moment unsigned magnitude is sandwiched by a and a+k, so it can stand in for the absolute error in the earlier tests, without a new analytic conclusion.

Three lateral archive draws: [Petersen’s marked matching intersections](https://github.com/eliottcassidy2000/math/commit/fc68639c96ee1c6bed337dee1b834a3ddff340b3), [Frobenius jet fibers with separate coordinate costs](https://github.com/eliottcassidy2000/math/commit/ca04274179fc0bbe6c985d9cfc2aa40031a7a779), and [marked Clebsch embeddings from square-sum tetrahedra](https://github.com/eliottcassidy2000/math/commit/c5d562f82f60b70395f56d116c8e0e30354b5dc9). They are useful analogies for named carriers and hidden costs; none is needed in the proof. The one-pair batch normalization here differs from [Hadamard’s parallel balanced arrival](https://github.com/eliottcassidy2000/math/blob/c7edc2279185e6395c508ab9a82200f84a739b08/research/grh-marked-append-only-exact-parallel-arrival-budget.md), where the auxiliary deviations can remain zero.

## Replay
Three reserve sizes, all sign prefixes through length eleven, 12285 boards. The replay checks profiles and bad-companion counts; the distance is given by the path proof above.
```js
function replay(k=3,depth=11){
 if(k<1)throw Error("need reserve");
 const n=2*k+1;let count=0;
 const deg=M=>M.map(r=>r.reduce((a,b)=>a+b,0));
 function visit(M,d,r){
  const n=M.length,m=(n-1)/2, ds=deg(M).map(v=>v-m);
  if(ds[0]!==d)throw Error("mark");
  let b=0, f=0;
  for(let j=1;j<n;j++)if(ds[j]){f++;if(ds[j]!==-Math.sign(d))throw Error("profile");
    if(d>0?!M[0][j]:M[0][j])b++;}
  if(f!==Math.abs(d)||b!==(d<0?Math.min(-d,k):0))throw Error("debt");
  count++;
  if(!r)return;
  for(const e of [-1,1]){
   let j=-1;
   if(d*e<0){
    const c=ds.map((v,i)=>i&&v===e?i:-1).filter(i=>i>0);
    j=c.find(i=>(d>0?M[0][i]:!M[0][i]))??c[0];
   }else if(e<0&&Math.abs(d)<k){
    j=ds.findIndex((v,i)=>i>=1&&i<=k&&v===0);
    if(j<0)throw Error("reserve");
   }
   const x=Array(n).fill(null);x[0]=+(e<0);
   if(j>=0)x[j]=1-x[0];
   let s=x.filter(v=>v===1).length;
   for(let i=0;i<n;i++)if(x[i]===null){x[i]=+(s<m+1);s+=x[i];}
   const B=M.map((row,i)=>[...row,x[i],1-x[i]]);
   B.push([...x.map(v=>1-v),0,1],[...x,0,0]);
   for(const i of (j<0?[0]:[0,j])){B[i][n]^=1;B[n][i]^=1;}
   visit(B,d+e,r-1);
  }
 }
 visit(Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+((j-i+n)%n>=1&&(j-i+n)%n<=k))),0,depth);
 return count;
}
console.log([1,2,3].map(k=>replay(k)));
```
