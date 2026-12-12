# The 81-site cut costs exactly 39 when all missed pure lines use one private direction

Use [Euler's weighted pure-line identity](https://github.com/eliottcassidy2000/math/blob/759aa90149bd9484e11ca42f93912ae537b92153/05-knowledge/results/euler_erdos151_no_bipartite_selector_on_81_and_pure_line_identity_20261212.md). On the 81-vertex eight-direction ternary Cayley graph, a monochromatic pure line costs 3 on a private direction and 5 on a shared direction. Euler gave a physical 39-miss cut, and [Shannon](https://github.com/eliottcassidy2000/math/blob/1edf703d7d16ae4032e575e6890aab8464df7ef4/05-knowledge/results/shannon_erdos151_weighted_vertex_cut_phase_threshold_20261212.md) proved the minimum is 45 with a nontrivial translation period.

**Result (finite-exact).** Euler's physical witness has 13 monochromatic pure lines, all on private direction 37. Among arbitrary physical binary vertex colorings in which every missed pure line is on one designated private direction, 13 is optimal and gives exactly **39** missed ambient triangles. The choice of private direction does not change this minimum. This does not rule out a better cut with missed lines on two or more directions. This concerns a cut in the ambient graph, not deletion from a fixed red selector.

## Certificate

There are 36 relation-plane cosets; every pure line is present in at least one. Each directly represents nine binary vertex bits. For the 27 cosets not containing the designated private direction, require all nine pure lines to be nonmonochromatic. The valid table has 42 patterns as in Euler's bipartite-selector calculation. In the nine remaining cosets require the six pure lines in the other two directions to be nonmonochromatic, giving 102 patterns. Each of the designated pure lines lies in exactly one of these nine cosets, so the sum of the selected local defect costs counts it once.

Filter all tables by feasible sets of values at their shared vertices. The sum of the minimum cost left in each table is a lower bound, even if the choices attaining those minima do not agree globally. Branch on the smallest remaining table until all are assigned. Global bit reversal permits setting vertex 0 to 0. The replay rejects every branch with total cost below 13 after **365,459** nodes. Checking the explicit witness by listing pure lines gives counts (0,0,0,0,0,0,0,13) in direction order. The last replay step explicitly checks linear automorphisms taking 37 to each private direction.

## Archive bearings

The 42 permissible plane words use a different 42 from the factor in the [September Hurwitz-area session](https://github.com/eliottcassidy2000/math/blob/a5a94232e75d8a07123dfadb2c7fc90109b50b0c/05-knowledge/results/ogg_triangular_chowla_20260927.md), where the triangle-group deficit is 1/42. Shannon's periodic optimum 54 is also the count of [audited order-nine maximal shavings](https://github.com/eliottcassidy2000/math/blob/98f9545fe77a9759501289cbe26702b6304855ac/05-knowledge/results/shaved_tournaments_proved_vs_conjectured_20261001.md), a count of classes, not a cost. The useful shared distinction in the latter comparison is named realizations versus a quotient: here the 39 cut needs physical vertex labels and breaks every translation symmetry.

```js


const S=[1,3,4,9,10,27,30,37], V=Array.from({length:81},(_,i)=>[1,3,9,27].map(p=>Math.floor(i/p)%3));
const enc=v=>v.reduce((s,x,i)=>s+x*3**i,0), add=(x,y)=>enc(V[x].map((z,i)=>(z+V[y][i])%3)), neg=x=>add(x,x);
const A=new Set(S.flatMap(s=>[s,neg(s)])), link=(x,y)=>A.has(add(y,neg(x))), T=[],P=new Map();
for(let a=0;a<81;a++)for(let b=a+1;b<81;b++)if(link(a,b))for(let c=b+1;c<81;c++)if(link(a,c)&&link(b,c)){
 T.push([a,b,c]);if(add(add(a,b),c)===0)continue;
 const u=add(b,neg(a)),v=add(c,neg(a)),L=[0,u,neg(u)].flatMap(x=>[0,v,neg(v)].map(y=>add(a,add(x,y)))).sort((a,b)=>a-b);
 P.set(L.join(),L);
}
const direction=(a,b)=>{const s=add(b,neg(a));return Math.min(s,neg(s));};
const active=37;
const tab=[...P.values()].map(L=>{
 const must=[], counted=[];
 for(const [a,b,c] of T){
  if(add(add(a,b),c)!==0||![a,b,c].every(x=>L.includes(x)))continue;
  const m=[a,b,c].reduce((s,x)=>s|1<<L.indexOf(x),0);
  (direction(a,b)===active?counted:must).push(m);
 }
 const mono=(i,m)=>!(i&m)||(i&m)===m;
 const R=[];
 for(let w=0;w<512;w++)if(!must.some(m=>mono(w,m)))
  R.push([w,counted.filter(m=>mono(w,m)).length]);
 return {L,R,act:counted.length!==0};
});
const I=V.map((_,i)=>tab.flatMap(({L},j)=>L.includes(i)?[j]:[]));
let nodes=0,best=13,first=null;
function search(D,R,W){
 nodes++; W=new Set(W);
 while(W.size){
  const p=W.values().next().value;W.delete(p);
  const {L}=tab[p],N=R[p].filter(([w])=>L.every((x,i)=>D[x]&(1<<(w>>i&1))));
  if(!N.length)return;
  R[p]=N;
  for(let i=0;i<9;i++){
   const x=L[i],s=N.reduce((q,[w])=>q|1<<(w>>i&1),0);
   if(s!==D[x]){D[x]=s;for(const j of I[x])if(p!==j)W.add(j);}
  }
 }
 const lower=R.reduce((z,L)=>z+Math.min(...L.map(x=>x[1])),0);
 if(lower>=best)return;
 let p=-1;
 for(let j=0;j<R.length;j++)if(R[j].length>1&&(p<0||R[j].length<R[p].length))p=j;
 if(p<0){best=lower;first=D.map(x=>x===2?1:0).join("");return;}
 for(const w of R[p]){
   const X=D.slice(),Z=R.slice();Z[p]=[w];search(X,Z,[p]);
 }
}
search(V.map((_,i)=>i===0?1:3),tab.map(x=>x.R),tab.map((_,i)=>i));

if(tab.filter(x=>x.act && x.R.length===102).length!==9 ||
 tab.filter(x=>!x.act&&x.R.length===42).length!==27 || nodes!==365459 || best!==13)
 throw Error("table or search certificate");
const X="001011100011010101110100011110100001100101011001011100110001011100011010011100101";
const profile=S.map(d=>V.filter((_,x)=>{
 const y=add(x,d),z=add(y,d);
 return x<Math.min(y,z)&&X[x]===X[y]&&X[y]===X[z];
}).length);
if(profile.join()!=="0,0,0,0,0,0,0,13")throw Error("witness");
const sv=[...A], images=new Map();
for(const a of sv)for(const b of sv)for(const c of sv)for(const d of sv){
 const z=[a,b,c,d]; const F=V.map((_,x)=>V[x].reduce((y,q,i)=>q===0?y:add(y,q===1?z[i]:neg(z[i])),0));
 if(new Set(F).size===81&&S.every(x=>A.has(F[x])))images.set(Math.min(F[37],neg(F[37])),z);
}
if([...images.keys()].sort((a,b)=>a-b).join()!=="4,9,30,37")throw Error("private orbit");
console.log({nodes,best,profile,images:[...images]});
```
