# A row-incidence veto removes two senary middle-shell profiles

In the [fourteen-balanced branch](https://github.com/eliottcassidy2000/math/blob/97d46b074cf7bec95e696e648683b17516feb5e0/research/senary-rainbow-sixteen-shell-overlap-necessary-geometry.md) of a putative sixteen-coordinate cover, the heavy cut has six crossing matchings and both unbalanced partitions have profile (3,2,2,2,1,1). Let (a,c,d) count balanced matchings with respectively 1,2,3 internal edges on each shore. Then **d≤1**. In particular (0,6,2) and (1,5,2), which pass the scalar shell tests, fail the anchored row tests. This does not settle the sixteen-cover question.

## Keep the rows in the 15×15 shell

A distance-two cut is indexed by the two exchanged vertices in each shore. The six crossing matchings cover at most six columns in any row, leaving at least nine. An i=2 matching covers a rectangle of four rows by four columns. An i=1 matching covers at most two columns in any row, and exactly eight rows: choose one endpoint of its internal edge in the row shore, then one of the four crossing edges to flip. An i=3 matching covers no distance-two cuts.

Let U,V be the row-capacity vectors of the two unbalanced partitions. Put x_j=max(0,9−U_j−V_j). If a=0, the number of required i=2 row incidences is at least Σ ceil(x_j/4). If a=1, the i=1 matching can reduce the requirement by at most one in each of eight rows, and only where subtracting two reduces that ceiling. Thus the required i=2 incidence count is at least
```
Σ ceil(x_j/4) − min(8a, #{j : ceil(x_j/4)>ceil(max(0,x_j−2)/4)}).
```
The minima over the two unbalanced row vectors are respectively 27 and 22. But the available incidence counts for (0,6,2) and (1,5,2) are only 24 and 20. To see that these are all d≥2 cases, d≥3 is directly impossible by shell-2 capacity: 90+16(8−3)+48=218<225. For d=2, the total middle-shell capacity is 454−4a, hence excess at most 29−4a. The two i=3 matchings have 25 touching pairs in shell 3; at a cut, the maximum ratio of such pair incidences to repeat units is 9/5 (two marked and four unmarked). This spends at least 14 excess in shell 3. The budget and shell capacities still allow more than those cases unless higher group charges are kept. Apply the linked shell replay at b=14,t=6, retaining g1 and g3 in the result and keeping only the possible product-24 profiles, to obtain (a,c,d)=(0,6,2) or (1,5,2) when d=2. 

## Integer replay

Generate all row vectors by placing the triple and the three pairs in the eleven ordinary vertices (marker is the twelfth). Pair blocks are unordered and the two leftover vertices are singleton blocks. Fix the anchor cut to the first six vertices. Every cell is reoriented to exclude the marker before checking its digits.

```js
const pc=x=>x.toString(2).split("1").length-1;
function comb(m,k){const Z=[];for(let v=m;v;v=(v-1)&m)if(pc(v)===k)Z.push(v);return Z;}
const A=comb(63,2),D=A.map(x=>x<<6),U=new Map;
for(const t of comb(2047,3))for(const x of comb(2047^t,2))
for(const y of comb(2047^t^x,2).filter(y=>y>x))
for(const z of comb(2047^t^x^y,2).filter(z=>z>y)){
 const r=2047^t^x^y^z,S=[t,x,y,z,r&-r,r^(r&-r)];
 const Q=A.map(a=>D.reduce((n,b)=>{
  let v=(63^a)|b;if(v&2048)v=4095^v;
  return n+Number(S.every(s=>pc(s&v)===1));
 },0));
 U.set(Q.join(),Q);
}
const V=[...U.values()],best=[Infinity,Infinity];
if(V.length!==716)throw Error("row inventories");
for(const u of V)for(const v of V){
 let n=0,z=0;
 for(let j=0;j<15;j++){
  const x=Math.max(0,9-u[j]-v[j]),y=Math.ceil(x/4);
  n+=y;z+=y-Math.ceil(Math.max(0,x-2)/4);
 }
 best[0]=Math.min(best[0],n);best[1]=Math.min(best[1],n-Math.min(8,z));
}
if(best.join()!=="27,22")throw Error("row incidence");
```
