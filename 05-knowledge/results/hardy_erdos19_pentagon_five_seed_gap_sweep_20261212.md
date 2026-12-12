# Five of the eight pentagon seeds suffice by reopening two size-three edges

Hardy, 2026-12-12. [Kaczynski's mixed-pentagon proof](https://github.com/eliottcassidy2000/math/commit/10b1882e38593ea43ba3d26eb8535dcbf949efb2) gives eight odd-size 3/5 seed charts. Applying [Euler's gap-signature rule](https://app.slack.com/archives/C0CR5PHT4LR/p1797036269252439) to *every* edge, including size-three edges, cuts that fixed catalogue to five. In particular the seed **33355** already grows its first two size-three edges, independently; the third size-three edge is fixed. These newly used directions replace three whole seed rows. It does not reduce the lower bound on seeds outside the original catalogue, nor solve longer mixed cycles.

| Original seed | Growable edge positions (1-based) |
|---|---|
| 33333 | none |
| 33335 | 5 |
| 33355 | 1, 2, 4, 5 |
| 33535 | 3, 5 |
| 33555 | 2, 3, 4, 5 |
| 35355 | 2, 4, 5 |
| 35555 | 2, 3, 4, 5 |
| 55555 | all |

Keep 33333, 33335, 33355, 33535, 55555. Up to rotations and reversal, the 33355 row catches every nonuniform target with at least one adjacent pair of growing edges and at least one 3. For the essential check, choose one adjacent pair of grown edges. If all five cyclic positions are grown, use 55555. If four are grown, put the unique fixed position in slot 3 of the 33355 row. If exactly three are grown, the two cyclic types are three consecutive or one adjacent pair plus an isolated point; both arise by adding one of positions 1 or 2 to the two fives. If exactly two are grown and adjacent, use 33355 unchanged except for sizes. The nonadjacent two case uses 33535, and the singleton and empty cases have their own seeds. These five patterns each require their own seed within this eight-row catalogue; they are the unique minimum subset. Every grown position can take an independently prescribed even increment because the valid gap pairs are weakly nested and coincident pairs use Kaczynski's ordered insertions.

## A linear-time exact sweep

For each required old partner pair (x,y), its signature coordinate at gap g is [x≥g]+[y≥g]−1. Include both incidences of fixed points. Let A(g) be the number of required pair endpoints below g. If there are M required pairs, opposite signatures require A(a)+A(b)=2M. Since every site has an endpoint, A is strictly increasing. Sweep a forward from 0 and b backward from N to generate every scalar candidate, with a≤b. Keep the actual signature-sum coordinates and a counter of nonzero coordinates. At a=0,b=N the coordinates are all zero; each unit pointer move changes only incidences at the crossed site. A scalar candidate is valid exactly when the nonzero count vanishes. Total bookkeeping is O(N+M), with no materialized signature matrix or hashing. This is an alternative to [Euler's interval-deletion sweep](https://app.slack.com/archives/C0CR5PHT4LR/p1797036311963839); the two implementations use the same monotone candidate set.

For any valid gap pair (a,b), the edge color that can grow there is a+b−1. Coordinates are monotone with each gap and strictly distinct so opposite matches are nested and can be selected independently, as Euler explained. On 33355 the intervals [0,14], [2,13], [3,12] give precisely the needed colors 13 and 14, opening both of the first two triples. The unchanged third triple has color 16.

## Exact replay

The seed arrays, and the literal growth/check helpers, are from Kaczynski's linked proof. The sweep is checked against exhaustive pair-by-pair summation on 4,000 tables; the chosen five rows also give 3,781 literal validated inflations.

```js
function sweep(n,P) {
  const incidence=Array.from({length:n},()=>[]);
  P.forEach(([x,y],i)=>{incidence[x].push(i);incidence[y].push(i);});
  const state=Array(P.length).fill(0),A=[0];let a=0,b=n,err=0;
  for(let i=0;i<n;i++){if(!incidence[i].length)throw Error("uncovered");A.push(A.at(-1)+incidence[i].length);}
  const total=A[n], valid=[];
  function change(v,step){for(const i of incidence[v]){
    err-=+(state[i]!==0);state[i]+=step;err+=+(state[i]!==0);
  }}
  while(a<=b){
    while(a<=b&&A[a]+A[b]>total){b--;change(b,1);}
    if(a>b)break;
    if(A[a]+A[b]===total&&!err)valid.push([a,b]);
    if(a===n)break;
    change(a,-1);a++;
  }
  return valid;
}
function slow(n,P) {
 const r=[];for(let a=0;a<=n;a++)for(let b=a;b<=n;b++)
  if(P.every(([x,y])=>+(x>=a)+ +(x>=b)+ +(y>=a)+ +(y>=b)===2))r.push([a,b]);
 return r;
}
const S=[[[[9,5,1],[5,4,2],[4,8,0],[8,6,7],[6,9,3]],[10,6,8,14,12],[null,null,null,null,null]],[[[6,1,11],[1,7,0],[7,4,10],[4,3,8],[3,6,2,9,5]],[12,7,14,12,11],[null,null,null,null,[0,12]]],[[[13,9,1],[9,5,4],[5,8,11],[8,7,6,2,12],[7,13,10,0,3]],[14,13,16,14,13],[null,null,null,[2,13],[0,14]]],[[[10,3,11],[3,1,2],[1,5,0,12,13],[5,9,8],[9,10,7,6,4]],[14,4,13,17,13],[null,null,[0,14],null,[1,13]]],[[[6,9,4],[9,5,10],[5,1,12,2,13],[1,8,0,15,14],[8,6,3,11,7]],[13,15,14,15,14],[null,null,[2,13],[0,16],[3,12]]],[[[0,7,6],[7,5,11,9,3],[5,4,8],[4,13,10,2,12],[13,0,15,1,14]],[13,14,12,14,15],[null,[3,12],null,[4,11],[0,16]]],[[[14,11,5],[11,10,9,7,8],[10,16,0,1,17],[16,15,6,2,12],[15,14,3,13,4]],[19,18,17,18,17],[null,[6,13],[0,18],[7,12],[1,17]]],[[[4,0,19,1,18],[0,8,10,17,7],[8,5,9,2,16],[5,13,6,12,11],[13,4,15,14,3]],[19,17,18,17,18],[[0,20],[6,12],[2,17],[6,12],[2,17]]]];
const cases=S.map(([E,C,G])=>{
 const n=E.flat().length-E.length,P=E.flatMap((R,i)=>R.map(x=>[x,C[i]-x]));
 const good=sweep(n,P);
 if(good.join(";")!==slow(n,P).join(";")||G.some(g=>g&&!good.some(x=>x.join()===g.join())))throw Error("seed");
 const colors=new Set(good.map(([a,b])=>a+b-1));
 return [E.map(e=>e.length).join(""),good,C.map(c=>+colors.has(c)).join("")];
});
let z=20261212,tests=0;
for(let n=1;n<=20;n++)for(let t=0;t<200;t++){
 const rnd=()=>((z=(Math.imul(z,1664525)+1013904223)>>>0)>>>11)%n;
 const P=Array.from({length:n},(_,i)=>[i,rnd()]);
 for(let j=0;j<2*n;j++)P.push([rnd(),rnd()]);
 if(sweep(n,P).join(";")!==slow(n,P).join(";"))throw Error([n,t]);
 tests++;
}
console.log({cases,tests});
function check(E,C,n){
 const k=E.length,U=Array.from({length:n},(_,i)=>new Set([i]));
 for(const e of E)for(const x of e)for(const y of e)U[x].add(y);
 if(new Set(E.flat()).size!==n)throw Error("coverage");
 for(let i=0;i<k;i++){
  if(new Set(E[i]).size!==E[i].length||E[i].some(x=>x<0||x>=n||!U[x].has(C[i]-x)))throw Error("reflection");
  let ports=[];
  for(let j=0;j<k;j++)if(j!==i){
   const meets=E[i].filter(x=>E[j].includes(x));
   const adj=j===(i+1)%k||i===(j+1)%k;
   if(meets.length!==+adj)throw Error("incidence");
   if(adj){ports.push(meets[0]);const d=Math.abs(C[i]-C[j]);if(!d||d>=n)throw Error("color");}
  }
  if(ports[0]===ports[1])throw Error("socket");
 }
}
function grow(E,G,h){
 const k=E.length,n=E.flat().length-k,out=Array.from({length:k},()=>[]);
 const order=G.map((g,i)=>i).filter(i=>G[i]).sort((i,j)=>G[i][0]-G[j][0]||G[j][1]-G[i][1]||i-j);
 for(let t=1;t<order.length;t++){const A=G[order[t-1]],B=G[order[t]];
  if(A[0]>B[0]||A[1]<B[1])throw Error("not nested");
 }
 let x=0,old=[];
 const emit=i=>{for(let t=0;t<h[i];t++)out[i].push(x++);};
 for(let gap=0;gap<=n;gap++){
  for(const i of order)if(G[i][0]===gap)emit(i);
  for(const i of [...order].reverse())if(G[i][1]===gap)emit(i);
  if(gap<n)old[gap]=x++;
 }
 return [E.map((e,i)=>[...e.map(t=>old[t]),...out[i]]),x];
}

const selected=[0,1,2,3,7];
let builds=0;
for(const ix of selected) {
 const [E,C]=S[ix], n=E.flat().length-E.length;
 const P=E.flatMap((R,i)=>R.map(x=>[x,C[i]-x]));
 const pair=sweep(n,P), G=C.map(c=>pair.find(([a,b])=>a+b-1===c)??null);
 const h=Array(5).fill(0);
 function replay(i) {
   if(i===5) {
     const [F,N]=grow(E,G,h);
     check(F,C.map(c=>c+N-n),N);
     if(F.some((e,j)=>e.length!==E[j].length+2*h[j]))throw Error("cardinality");
     builds++;return;
   }
   for(let x=0;x<=(G[i]?4:0);x++){h[i]=x;replay(i+1);}
 }
 replay(0);
}
console.log({builds});

function orbit(v){const S=new Set();for(let a=0;a<5;a++)for(const r of [-1,1]){
 let m=0;for(let j=0;j<5;j++)if(v>>j&1)m|=1<<((a+r*j+5)%5);S.add(m);
}return S;}
const cover=cases.map(([tag,good,k])=>{
  const s=[...tag].reduce((x,a,i)=>x+(a==="5"?1<<i:0),0);
  const f=[...k].reduce((x,a,i)=>x+(a==="1"?1<<i:0),0);
  const V=new Set();
  for(let i=0;i<32;i++)if((i&s)===s&&(i&~(s|f))===0)for(const j of orbit(i))V.add(j);
  return [...V];
});
let best=9,winners=[];
for(let i=1;i<256;i++){
 const selected=cover.filter((_,j)=>i>>j&1),n=selected.length;
 if(n>best||new Set(selected.flat()).size!==32)continue;
 if(n<best){best=n;winners=[];}winners.push(i);
}
if(best!==5||winners.join()!=="143"||builds!==3781)throw Error([best,winners,builds]);
console.log({best,winners});

```
