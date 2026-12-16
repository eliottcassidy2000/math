# The six Petersen seam counts: exact integer support, not just a convex hull

**Proved.** In a uniform spanning tree of KG(6,2), let X_i count the selected edges crossing the shore of duads containing label i. Each sorted vector x_1≤…≤x_6 of integers occurs **if and only if** its total is 56 and its first k coordinates sum to at least
```
5, 12, 19, 29, 42, 56   (k=1,…,6).
```
There are exactly **172 sorted vectors**. In particular there are no lattice holes in the convex hull, which is the convex hull of all permutations of (5,7,7,10,13,14). The inequalities and convex hull have a direct proof. The matrix-tree calculation independently reproduces [Parmenides’s exact integer feasibility census](https://github.com/eliottcassidy2000/abstract-structures/blob/fc27d59c4dda7ea546e89c57d855fde80c32a24a/switching-cut-legality/nine-clock-seam-integral-permutahedron.md) and adds the multiplicity of every profile.

This extends the [two-seam joint law and matching/divisor chart](https://github.com/eliottcassidy2000/math/blob/c75293ee8debf6684e2acea5d4bf824f33b4f726/research/paley-nine-joint-petersen-seams-and-fus-matching-chart.md). In the matching picture the marks name overlaps. This theorem concerns their actual simultaneous crossing counts, not a claim that proper-divisor weights or independent binomial marginals multiply.

## Direct inequalities and an exposed tree

Each selected edge joins disjoint duads. Label the edge by the unused duad, and write Y_i=14−X_i for the number of unused duads containing i. Then ΣY_i=28. For any k distinguished labels the sum of their Y_i is at most 9,16,23,27,28,28, respectively:
- One label names only edges inside the induced ten-vertex Petersen complement, so a tree can keep at most nine.
- A pair is unused on at most three selected edges (there are exactly three ways to split the other four labels into duads). An edge incident to the duad of the marked pair contributes zero and at least one such edge is required to connect that vertex. Thus the pair gets at most 14+3−1.
- For three labels at most nine edges contribute twice, three per unused pair. Thus their total is at most 14+9.
- For four labels, total 28 would require every chosen edge to use the two other labels in its endpoints. That subgraph is disconnected: duads containing exactly one of the two only connect to their own type, while duads containing neither only connect to the duad containing both. Thus at least one unit is lost.
- The last two bounds follow from the total.

A tree meeting all inequalities simultaneously is
```
34|56 35|46 36|45 24|56 25|46 26|45 23|56
25|36 23|46 14|56 15|46 16|45 13|56 12|56
```
where a bar joins disjoint duads. The fourteen listed edges connect all fifteen vertices; the unused-label vector is (9,7,7,4,1,0). Relabeling gives all permutations. That these vertices exhaust the convex hull follows by sorting any linear objective and telescoping with nonnegative successive-coefficient differences against the partial-sum bounds. This argument alone would not rule out integer holes.

## Why the integer calculation is exact

Give each edge weight equal to the product of the variables of its unused labels, and set variable 6 to one. The weighted matrix-tree determinant has the count of each prescribed Y as a nonnegative coefficient. We recover it by base packing: evaluate variable i at B^(10^(i−1)) for i≤5 with B=2^33, and let the remaining variable equal one. The degree of each variable is at most nine by the forest bound, so distinct exponent tuples occupy distinct digits. The graph has 7,688,671,875 spanning trees, below B, so not even the largest coefficient carries into another digit. The sixth coordinate is recovered from total degree 28. Bareiss elimination uses exact BigInt divisions throughout. Enumerating partitions of 28 under the partial-sum bounds and extracting one digit for each gives 172 positive coefficients, with no missing vector; orbit sizes sum back to the total tree count. At the extreme labeled vector (9,7,7,4,1,0) there are exactly six trees.

A Petersen complement has X_i−4 connected components. Thus the number of complements with at most two components is never three. Its probabilities at zero, one, and two are respectively
`614101/703125, 88448/703125, 64/78125`.
The two-complement probability agrees with the pair law; the integer support and all three probabilities are read from the same determinant here. The modal **specified** vector is a fixed labeling of (9,9,9,9,10,10), with 12,548,001 trees. The modal **unordered** profile is instead (8,8,9,10,10,11): it has 180 distinct labelings, each with 4,359,507 trees, or 784,711,260 trees in all. This distinction is a direct geometric example of a different mode after forgetting the named seams.

## Replay (Node.js)

```js
const V=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)V.push((1<<i)|(1<<j));
const L=Array.from({length:14},()=>Array(14).fill(0n)), step=[1,10,100,1000,10000,0],bit=33,base=(1n<<33n)-1n;
let E=[];for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)if(!(V[i]&V[j])){
 let U=63^(V[i]|V[j]),ex=step.reduce((s,a,k)=>s+((U>>k&1)?a:0),0);
 let w=1n<<BigInt(bit*ex);if(i<14)L[i][i]+=w;if(j<14){L[j][j]+=w;L[i][j]-=w;L[j][i]-=w;}E.push([i,j,U]);
}
let d=1n;for(let k=0;k<13;k++){
 let f=L[k][k];if(f<=0n)throw Error("bad pivot "+k);
 for(let i=k+1;i<14;i++)for(let j=i;j<14;j++){let z=(L[i][j]*f-L[i][k]*L[k][j])/d;L[i][j]=z;L[j][i]=z;}
 d=f;
}
const out=[], holes=[];let sum=0n,n=0;const cap=[9,16,23,27,28,28];
function collect(a,max,remain){if(a.length===6){if(remain)return;
 if(a.some((_,i)=>a.slice(0,i+1).reduce((s,v)=>s+v,0)>cap[i]))return;
 let ex=step.reduce((s,k,i)=>s+k*a[i],0),N=(L[13][13]>>BigInt(bit*ex))&base;
 let c={};for(let j of a)c[j]=(c[j]??0)+1;let m=720;for(let x of Object.values(c))for(let y=2;y<=x;y++)m/=y;
 sum+=BigInt(m)*N;n++;(N?out:holes).push([a,N.toString()]);return;
}
for(let j=Math.min(max,remain);j>=0;j--)if(remain-j<=(5-a.length)*j)collect([...a,j],j,remain-j);}
collect([],9,28);
if(sum!==7688671875n)throw Error("tree count "+sum);
if(n!==172||out.length!==172||holes.length)throw Error("integer support");
const extreme=out.find(([v])=>v.join()==="9,7,7,4,1,0");
if(extreme[1]!=="6")throw Error("extreme count");
let B=[0n,0n,0n];
for(const [Y,N] of out){
 let f={};for(const k of Y)f[k]=(f[k]??0)+1;
 let mult=720n;for(const k of Object.values(f))for(let j=2;j<=k;j++)mult/=BigInt(j);
 B[Y.filter(y=>y>=8).length]+=mult*BigInt(N);
}
if(B.join()!=="6715194435,967178880,6298560")throw Error(B);
console.log(n,out.length,B.map(String));
```
