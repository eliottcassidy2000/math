# A non-Ferrers Busch seam costs at least p+q−1 rotation paths

2026-12-11. Let two induced strong tournament factors A,B meet at v, take any Hamiltonian cycle of each rooted at v, and let p=|A|−1 and q=|B|−1. Write D for the cross orientation matrix in those cycle lists, with a 1 meaning a_i→b_j. If D is not Ferrers (rows increasing, columns decreasing), then

    H(T)−H(A)H(B) ≥ p+q−1 = |V(T)|−2.

This is a sharper consequence than a small edit radius: in a seam with strictly less than |V(T)|−2 excess, every choice of rooted cycle orders gives an **exactly** Ferrers matrix. The bound is attained by the rotation-only surplus for all p≥1, q≥2 in a one-entry non-Ferrers example below. Its sharpness is not asserted for the full tournament path surplus. This develops [Euclid's linear edit argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796956948878239) and the [archived cycle-rotation fiber count](chanpak_ferrers_seams_20261115/README.md).

## A row descent charges q+p−1 witnesses

Use the prefix shuffle tables X,Y,F=X+Y in the archive. The reverse-converse suffix table may keep the sides instead of swapping them: use D*(i,j)=1−D(p+1−i,q+1−j). A prefix-bad cell has F>1. A suffix-bad cell is a reverse-converse prefix-bad cell, transported to original **edge** coordinates (i,j)↔(p+1−i,q+1−j). The rotation-fiber lower bound pays at least the number of prefix-bad cells plus the number of suffix-bad cells, even when two different cells use the same fiber, because ab−1≥(a−1)+(b−1) for a,b≥1.

Assume the adjacent row descent D(i,j)=1, D(i,j+1)=0.

**(a) At least q bad cells along row i.** A row of the actual prefix table dominates the one-A-vertex shuffle table for the same 0/1 word. To see this, X(i,0)=1 and, for l>0, X(i,l)≥1−D(i,l): if D(i,l)=0 the recurrence gives X(i,l)=F(i−1,l)≥1. Then Y(i,l)=Y(i,l−1)+D(i,l)X(i,l−1) dominates the one-A recurrence, as claimed. In the one-vertex table the number of shuffles of a prefix of the B-list is 1 plus its number of 10 descents: an interior insertion uses a 01 gap, and the two boundary insertions account for the difference between the numbers of ascents and descents. The given descent therefore makes every prefix cell of row i from j+1 through q bad. Apply the same statement to the reversed and complemented row in D*: it makes every suffix cell of row i from 1 through j bad. This is a charge of q.

**(b) Another p−1 off-row cells.** At (i,j+1), both ending states are positive: X comes from its 0 and Y has propagated horizontally from the preceding 1. This kind of badness persists down the column. When the next D entry is 0, its X equals the previous total and is at least two, staying so thereafter by column monotonicity. When it is 1, X remains at least one and the new Y is at least one, since it equals the total immediately to its left. Thus every row strictly below i has a prefix-bad cell in column j+1. In the reversed converse, the reflected descent yields a suffix-bad cell in column j on every row strictly above i. These p−1 charges are separate from (a).

A vertical ascent (0 above 1) is the same argument after exchanging A and B, which transposes and complements the cross matrix. Every non-Ferrers matrix has an adjacent row descent or an adjacent column ascent. This proves the bound.

## Equality for the rotation subtotal and a structural consequence

Take only D(1,q−1)=1, all other entries zero, with q≥2. The prefix table has excess 1 at (i,q) for every i>0 and nowhere else. In D* or the equivalent swapped suffix convention, the suffix bad cells in original edge coordinates are the first q−1 cells of row 1, each with excess 1. Their rotation fibers do not intersect the prefix-bad fibers: the prefix fibers use B-prefix length q and the suffix fibers have B-prefix length at most q−2. So the rotation subtotal is exactly p+q−1.

In a small-excess split the exact Ferrers property holds simultaneously for all rooted cycle orders. One can quotient each list before enumerating seams: on A−{v}, put an arrow a→a' if some rooted cycle lists a before a'. This is a semicomplete directed graph; its strongly connected components form an ordered chain. Each column of D is nonincreasing on every arrow and hence constant on each component. Apply the analogous construction on B−{v} for rows. Thus the seam lives on the two resulting ordered chains of components, with weak Ferrers interleaving. When the [archived stability theorem](chanpak_busch_stability_20261115/README.md) applies to total excess 2 or 4 and the top surplus is less than |V(T)|−2, this removes every off-Ferrers edit at the top split. It does not classify the exactly Ferrers seams or account for nonrotation path surplus.

## Finite replay

```js
function pg(p,q,D){
 const scan=(p,q,D)=>{const X=Array.from({length:p+1},()=>Array(q+1).fill(0)),Y=X.map(x=>x.slice()),F=X.map(x=>x.slice());for(let i=0;i<=p;i++)for(let j=0;j<=q;j++){if(!i){Y[i][j]=1;F[i][j]=1;continue;}if(!j){X[i][j]=1;F[i][j]=1;continue;}X[i][j]=X[i-1][j]+(1-D(i-1,j-1))*Y[i-1][j];Y[i][j]=Y[i][j-1]+D(i-1,j-1)*X[i][j-1];F[i][j]=X[i][j]+Y[i][j];}return F;};
 const F=scan(p,q,D),G=scan(q,p,(i,j)=>D(p-1-j,q-1-i));let L=0;for(let i=0;i<=p;i++)for(let j=0;j<=q;j++)L+=F[i][j]*G[q-j][p-i]-1;
 let dp=Array(q+1).fill(0);for(let i=0;i<p;i++){const nd=dp.map((_,j)=>{let v=0;for(let k=0;k<q;k++)if(D(i,k)!==+(k>=j))v++;return Math.min(...dp.slice(0,j+1))+v;});dp=nd;}
 return [Math.min(...dp),L];
}
let matrices=0, examples=0;
for(let p=1;p<=4;p++)for(let q=1;q<=4;q++)for(let bits=0;bits<2**(p*q);bits++){
 const [d,L]=pg(p,q,(i,j)=>1&(bits>>(i*q+j)));
 if(d&&L<p+q-1)throw Error([p,q,bits,d,L]); matrices++;
}
for(let p=1;p<=20;p++)for(let q=2;q<=20;q++){
 const [d,L]=pg(p,q,(i,j)=>+(i===0&&j===q-2));
 if(d!==1||L!==p+q-1)throw Error([p,q,d,L]); examples++;
}
if(matrices!==74954||examples!==380)throw Error([matrices,examples]);
```
