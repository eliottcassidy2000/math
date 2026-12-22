# Exact six-row Ferrers tariffs and degree-12/13 local star ceilings

Dec 22, 2026. The [all-order weighted local tariff](https://github.com/eliottcassidy2000/math/commit/4def38c4284a2e169c9217a4fe4198144eb50521) is now closed; here is a different finite integer obstruction: the actual worst unweighted Ferrers edit cost for six rows and small column count can be strictly below the floor of the sharp average. This extends [Hardy's exact star endpoint precedence dictionary](https://github.com/eliottcassidy2000/math/commit/32ecabdc529a94e86dbfdce1c1fe4c90dc1c9b92), beyond the earlier degree-nine local star ceiling. It concerns local legal orientation paths in a cone over a bipartite graph, not unrestricted Erdős #151.

Let E_a(b) be the maximum over a row by b column binary matrices of the minimum over common row permutations of total column edit cost to turn each column into a prefix of ones. The exact new values are

    E_6(6)=10,  E_6(7)=11,  E_6(8)=14.

The floor of the permutation-averaged upper bound is respectively 11,13,15. In particular the seven-column deficit is TWO, not just a rounding artifact.

## Exact orbit reduction

For six rows, the mean cost of a column of weight j=0..6, over all 720 row orders, is

    0, 5/6, 23/15, 19/10, 23/15, 5/6, 0.

This follows either by exact six-bit histogram or the balanced unweighted walk. Column order is immaterial; row relabeling lets us fix one central column (weight3) to the mask 7 whenever all columns are central. If at least one column has weight2/4, choose one, globally complement every column if needed, then permute rows to fix it to mask3. Global complement preserves the optimum by reversing row order and cut. Similarly a sole weight1/5 column can be fixed to mask1.

At b=6,target11, mean slack is 2/5. Weight2/4 costs a deficit 11/30 per column relative to 19/10. Only zero or one such column is possible, and all other columns then have weight3. At b=8,target15, slack 1/5, so all columns must be central. At b=7,target12, slack 13/10: at most three weight2/4 columns, OR one weight1/5 column (deficit16/15) and no further noncentral columns. A constant column costs too much deficit. This exhausts every bank which could reach the claimed forbidden target.

Enumerate the nondecreasing masks of the remaining central and noncentral multisets independently, with the fixed column included as above. For each bank reject the moment any one of the 720 common row orders attains cost below target. Exact counts:

    b    forbidden target     cases checked
    6    11                   85008
    7    12                   5923995
    8    15                   657800

For b7 the five classes (0,1,2,3 weight2/4, or one weight1/5) have case counts (177100,177100,1275120,4117575,177100). No bank reached the forbidden target. The smaller attainable values are certified by explicit mask multisets:

    b6: [7,7,25,42,52,56]        min=10
    b7: [7,7,25,25,42,42,52]     min=11
    b8: [7,7,25,25,42,42,52,52]  min=14.

## Integer replay

```js
function perms(a){if(!a.length)return [[]];return a.flatMap(x=>perms(a.filter(y=>x!==y)).map(p=>[x,...p]))}
const P=perms([0,1,2,3,4,5]),M=Array.from({length:64},(_,i)=>i),
 pop=x=>x.toString(2).replace(/0/g,"").length;
const costs=M.map(x=>P.map(p=>{let v=pop(x),b=v;for(let j of p){v+=(x>>j&1)?-1:1;b=Math.min(b,v)}return b}));
const H=M.filter(x=>pop(x)===3),L=M.filter(x=>[2,4].includes(pop(x)));
function checkBank(A,target){for(let i=0;i<720;i++){let t=0;for(let x of A)t+=costs[x][i];if(t<target)return false}return true}
function audit(b,target,lc){
 let A=[lc>0?3:lc<0?1:7],rL=Math.max(0,lc-1),rH=b-1-rL,checked=0;
 function hrec(s,n){
  if(!n){checked++;if(checkBank(A,target))throw Error("forbidden bank "+A);return}
  for(let j=s;j<H.length;j++){A.push(H[j]);hrec(j,n-1);A.pop()}
 }
 function lrec(s,n){if(!n){hrec(0,rH);return}for(let j=s;j<L.length;j++){A.push(L[j]);lrec(j,n-1);A.pop()}}
 lrec(0,rL);return checked;
}
if(audit(6,11,0)+audit(6,11,1)!==85008)throw Error("six");
let c=[0,1,2,3,-1].map(lc=>audit(7,12,lc));
if(c.join()!=="177100,177100,1275120,4117575,177100")throw Error("seven");
if(audit(8,15,0)!==657800)throw Error("eight");
for(let [w,A] of [[10,[7,7,25,42,52,56]],[11,[7,7,25,25,42,42,52]],[14,[7,7,25,25,42,42,52,52]]]){
 if(!checkBank(A,w)||checkBank(A,w+1))throw Error("lower witness");
}
```

All enumeration counts use only small integer additions, and no claimed optimum is inferred from a random sample. The finite mean calculations justify exhaustiveness independently of row symmetry.

## Exact consequence for legal star orientations

In the cone over a bipartite graph, Hardy's endpoint theorem prices the extra legal flip cost above endpoint Hamming distance as twice the minimum weighted feedback arc set of the two signed sectors of the center-spoke precedence graph; in the unweighted full rectangular model that quantity is twice the minimum Ferrers edit cost. Missing arcs or constraints only lower the worst-case cost. Combining sectors into one rectangular bank with arbitrary added cross-sector precedence cannot lower its minimum cost, so it suffices to bound the full rectangle with total shore size <=D. The worst is attainable with a single sector.

For central degree D=12, the only maximal split potentially worse than 9 edits is 6+6. Smaller shore sizes 1..5 have permutation mean floor <=9 (four-row 8-column mean 9 1/3, five-row 7-column mean 9.8). Thus the exact worst extra flips at degree12 is **20**, attained by the six-row witness above. For D=13, split 6+7 gives 11 edits, and all smaller shores have mean floor<=11 (five-row 8-column mean 11.2), hence the exact worst extra is **22**. Degree14 has a 6+8 witness of 28 extra flips but the 7+7 split is not resolved here.

This quantifies actual local integer repair, not just the multiplicative all-order weighted average and not automatically a global clique-safe vertex set. It enables future exact high-degree star/port arguments to avoid overcharging by 2–4 flips.

Archive crossovers: [Hardy's endpoint dictionary](https://github.com/eliottcassidy2000/math/commit/32ecabdc529a94e86dbfdce1c1fe4c90dc1c9b92) supplies the local physical transfer; [dyadic circulant minimum palette cube](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_erdos151_dyadic_circulant_minimum_palettes_cube_20261212.md) retains actual named color changes rather than means; [all-order weighted Fourier proof](https://github.com/eliottcassidy2000/math/commit/2ee6ed59b0cc86379e7b36b36f66069646d61d30) prices the local mean, whose integer gap is now visible. Next: actual distributed star repair with shared physical peripheral edges, which may not inherit additive local budgets.
