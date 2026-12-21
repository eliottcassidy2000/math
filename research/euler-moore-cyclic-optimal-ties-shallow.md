# Optimal positive-tie counts with a short common displacement

Refine the [cyclic Moore certificate](https://github.com/eliottcassidy2000/math/blob/1e04a8d8f8df0ea52ec182b7324de2e051f4cd52/research/euler-moore-optimal-ties-depth-fourteen.md). Keep a common displacement rather than a common reference point. Let z_j be a spanning family of integral affine relations summing to zero, and S_j their positive coefficient masses. Choose a power of two H>max S_j and distinct point labels a,b. Set

    X_j = (z_j^- + (H−S_j)e_b)/H
    Y_j = (z_j^+ + (H−S_j)e_b)/H
    P_j = X_j + (e_a−e_b)/H.

The lists are nonnegative. One unit of padding at b lets us shift the subject; no global reference shares are needed. Use the tie at P_j between X_j and Y_j. In the intended drawing, both lengths equal the positive distance between a and b scaled by 1/H. In the Moore application the positive and negative supports each have at least two labels. P_j does not lose any negative-support label, so two distinct representatives from that support serve P_j and X_j, and a positive-support representative serves Y_j. The lists are distinct (P_j is separated from both alternatives in the intended drawing). This verifies the [paper's Participation rule](https://hexagonmath.org/pdf/2612.05419v1).

In any compatible drawing, X_j−P_j is one common vector, and Y_j−X_j is the image of z_j/H. Sum the squared-distance equalities. The common cross term disappears by Σz_j=0 and the remaining sum of squared relation lengths must vanish. Taking r+1 cyclic projector-column differences certifies the affine nullity r at the optimal positive-tie count, by the [signed-lift lower bound](https://github.com/eliottcassidy2000/math/blob/72812cda8386b9c90fc09b0164628e09e69e5e8c/research/space-from-reason-exact-affine-rank-ceiling-tie-budget.md).

For hypothetical degree 57, the smaller mass is 63 and the larger is 64. Thus H=128 always works: 1521 or 1730 ties at depth seven. On the nearer side, any affine simplex of 1521 columns of A−7I has a Hamilton cycle using original nonedges: the complement on the selected vertices has minimum degree at least 1463, so Dirac applies. All selected relations have mass 63, and H=64 gives 1521 ties at depth six. These depth bounds are not claimed to be minimal. Graph existence remains conditional.

## Petersen check and a far-side obstruction for this cyclic recipe

With vertices labeled by 2-subsets and disjointness adjacency, the near cycle 01,03,04,02,12 gives five mass-three relations, hence five positive ties at depth two. The four differences to the first column have determinant 3 on rows 01,02,03,04 for A−I. The far side uses six ties at depth three, e.g. cycle 01,02,03,04,12,13: the five differences to the first column have determinant −6 on rows 01,02,03,12,13 for A+2I.

In contrast, the far-side mass-three pairs are the original edges. No six-cycle in the Petersen graph can form an affine simplex of six far-projector columns. In the disjointness model, the exact replay below certifies that all 120 oriented rooted six-cycles have rank four for the far-projector column differences. This is only a restriction on the cyclic recipe, not a lower bound for all possible depth-two comparison records.

Exact replay:
```js
const V=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push(""+i+j);
const adj=(a,b)=>![...a].some(x=>b.includes(x));
const B=(s,i,j)=>i===j?s:+adj(i,j);
function rank(rows){
 let k=0;
 for(let c=0;c<rows[0].length;c++){
  let i=rows.findIndex((r,j)=>j>=k && r[c]!==0n);
  if(i<0)continue;
  [rows[i],rows[k]]=[rows[k],rows[i]];
  for(let t=k+1;t<rows.length;t++)if(rows[t][c]){
   const a=rows[k][c],b=rows[t][c];
   rows[t]=rows[t].map((v,l)=>a*v-b*rows[k][l]);
  }
  k++;
 }
 return k;
}
const cols=(s,p)=>V.map(i=>p.slice(1).map(j=>BigInt(B(s,i,j)-B(s,i,p[0]))));
const hist={};
function scan(p){
 if(p.length===6){
  if(adj(p[0],p[5])){
   const k=rank(cols(2,p));
   hist[k]=(hist[k]??0)+1;
  }
  return;
 }
 for(const v of V)if(!p.includes(v)&&adj(p.at(-1),v))scan([...p,v]);
}
for(const v of V)scan([v]);
if(hist[4]!==120 || Object.keys(hist).length!==1)throw Error("six-cycles");
if(rank(cols(-1,["01","03","04","02","12"]))!==4)throw Error("near");
if(rank(cols(2,["01","02","03","04","12","13"]))!==5)throw Error("far");
```
