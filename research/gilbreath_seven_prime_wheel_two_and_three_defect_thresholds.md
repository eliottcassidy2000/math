# Two and three missed labels: the exact prime-width pair exceptions

The [one-defect certificate](https://github.com/eliottcassidy2000/math/blob/7ad5fd0dbbc31c1cb1fc41ad43a5cf1553ba009c/research/gilbreath_seven_prime_hitting_set_one_defect_robustness.md) left all 21 pair obstructions intact at prime q≥257. The first relaxation is sensitive to both the budget and the width:

* At q=257 even **two** missed labels leave all 21 pair obstructions. With **three**, only (23,29) opens.
* The first prime width permitting any two-defect pair is **263**, on (23,29). The last prime width with any two-defect pair is **307**, on (17,29).
* With three missed labels the last prime exception is **337**, on (23,29).

In the table, a surviving pair means that a normalized tent on precisely that pair wheel 15ab can have at most the given number of nonunit physical labels. It means that the corresponding divisibility edge is no longer certified by this test, not that a tent with that scale exists. All other prime parameters q≥257 have no surviving pair for either budget.

```
q    at most 2          at most 3
257  none               23–29
263  23–29              23–29
269  23–29              23–29
271  none               23–29
277  23–29              19–29,23–29
281  19–29,23–29         19–29,23–29
283  23–29              23–29
293  23–29              23–29
307  17–29              17–29,23–29
311  none               23–29
313  none               23–29
317  none               23–29
337  none               23–29
```

For a scale coprime to 15, every still-forbidden pair (a,b) forces a or b into the scale, even if two or three physical labels are unrestricted and all other marked prime labels exceed 29. The missing edges in this table all meet 29, so they never allow three of the seven wheel primes to be omitted. Thus the pair tests **always force at least five primes**. If a row has no exception at the budget in question, they force six. Where (23,29) is an exception, their least scale lower bound is 323,323; at q=307 with exactly the two-miss budget it is 437,437. These are necessary graph bounds, not joint realization claims.

## Exact costs and completeness

The signed tent has first two half-gaps equal, successive absolute increments 1,…,q,q,…,1, and last two half-gaps equal. As in the one-miss proof, join two rising paths at their common central gap, and read backwards with the labels negated. For budget K, retain K+1 bitsets per height by the exact number of nonunit labels. If a pair of half-paths uses i and j misses and there are h nonunit labels among their two shared endpoints, the physical cost is exactly i+j−h. Both paths already contain those endpoints, so no admissible path of cost at most K can require a local layer larger than K. The replay separately checks the recurrence against literal sign-word enumeration on four small wheels. For every large wheel it continues until all four layers vanish; the last such extinction is at q=717, so the prime exception table is not merely a finite-window estimate.

```js
function defects(ps,K,B){
 const P=ps.reduce((a,b)=>a*b,1),one=1n,mask=(one<<BigInt(P))-one;
 let U=0n;for(let t=P-1;t>=0;t--)U=(U<<one)|BigInt(+ps.every(p=>t%p));
 const V=mask^U,neg=Array.from({length:P},(_,v)=>(P-v)%P),sh=neg.map((_,v)=>BigInt(2*v%P)),rest=sh.map(x=>BigInt(P)-x);
 const R=(x,v)=>((x<<sh[v])|(x>>rest[v]))&mask;
 const seam=neg.map((_,v)=>[U&R(U,v),U^R(U,v),V&R(V,v)]);
 let A=Array.from({length:K+1},()=>Array(P).fill(0n)),G=A.map(x=>x.slice());
 for(let v=0;v<P;v++){
  let w=[U,V];for(const shift of [1,2]){
   let a=U;for(let i=0;i<shift;i++)a=R(a,v);
   w=Array.from({length:w.length+1},(_,i)=>((w[i]??0n)&a)|((w[i-1]??0n)&(mask^a)));
  }
  for(let k=0;k<=K;k++)A[k][v]=w[k]??0n;
 }
 const out=[];let gone=0;
 for(let q=1;q<=B;q++){
  const h=q%P;let alive=false;
  for(let v=0;v<P;v++){
   let a=v+h,b=v-h;if(a>=P)a-=P;if(b<0)b+=P;
   let prev=0n;
   for(let k=0;k<=K;k++){const z=R(A[k][a]|A[k][b],v);G[k][v]=(z&U)|(prev&V);prev=z;if(G[k][v])alive=true;}
  }
  const yes=Array(K+1).fill(false);
  for(let v=0;v<P;v++){
   if(yes.every(Boolean))break;
   if(!G.some(g=>g[v])||!G.some(g=>g[neg[v]]))continue;
   const x=G.map(g=>R(g[neg[v]],v));
   for(let i=0;i<=K;i++)if(G[i][v])for(let j=0;j<=K;j++)if(x[j]){
    const s=G[i][v]&x[j];if(!s)continue;
    for(let h=0;h<=Math.min(2,i,j);h++)if(i+j-h<=K&&(s&seam[v][h]))yes[i+j-h]=true;
   }
  }
  out.push(yes.findIndex(Boolean));if(!alive){gone=q;break;}[A,G]=[G,A];
 }
 return {out,gone};
}

function brute(ps,q){
 const P=ps.reduce((x,y)=>x*y,1),steps=[0,...Array.from({length:q},(_,i)=>i+1),...Array.from({length:q},(_,i)=>q-i),0];
 const U=t=>ps.every(p=>t%p!==0);let least=4;
 for(let v=0;v<P;v++)for(let a=0;a<P;a++)for(let w=0;w<2**(2*q);w++){
  let cur=v,l=a,b=[],i=0,index=0;if(!U(l))b.push(index);
  l=(l+2*cur)%P;index++;if(!U(l))b.push(index);
  for(const d of steps){
   if(d)cur=(cur+P+((w>>i++&1)?d:-d))%P;
   l=(l+2*cur)%P;index++;if(!U(l)){b.push(index);if(b.length>=least)break;}
  }
  least=Math.min(least,b.length);
 }
 return least===4?-1:least;
}

for(const ps of [[3],[5],[3,5],[5,7]]){
 const a=defects(ps,3,5).out;
 if(JSON.stringify(a)!==JSON.stringify(a.map((_,i)=>brute(ps,i+1))))throw Error("literal cross-check");
}
const exp=[[7,11,91,25,35,50,50],[7,13,98,31,35,50,58],[7,17,112,31,35,54,58],[7,19,112,31,35,58,58],[7,23,112,31,35,58,58],[7,29,112,31,35,58,58],[11,13,151,43,50,87,87],[11,17,172,43,51,79,95],[11,19,168,50,51,79,87],[11,23,177,50,51,96,105],[11,29,204,50,51,126,126],[13,17,202,60,75,109,123],[13,19,232,70,82,124,134],[13,23,251,100,100,169,169],[13,29,268,109,134,156,176],[17,19,288,130,130,142,143],[17,23,374,123,126,187,187],[17,29,447,130,168,307,307],[19,23,454,154,184,235,237],[19,29,595,220,220,281,281],[23,29,717,251,285,400,400]];
const tests=exp.map(([a,b,gone,...L])=>{
 const z=defects([3,5,a,b],3,gone);
 if(z.gone!==gone||String(L)!==String([0,1,2,3].map(k=>z.out.findLastIndex(v=>v>=0&&v<=k)+1)))throw Error("cutoff for "+a+","+b);
 return [a,b,z.out];
});
const prime=n=>n>=2&&!Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).some(p=>n%p===0);
const t=Array.from({length:466},(_,i)=>257+i).filter(prime).map(q=>[q,...[2,3].map(k=>tests.filter(([a,b,o])=>o[q-1]>=0&&o[q-1]<=k).map(([a,b])=>[a,b]))]).filter(r=>r[1].length||r[2].length);
if(JSON.stringify(t)!==JSON.stringify([[257,[],[[23,29]]],[263,[[23,29]],[[23,29]]],[269,[[23,29]],[[23,29]]],[271,[],[[23,29]]],[277,[[23,29]],[[19,29],[23,29]]],[281,[[19,29],[23,29]],[[19,29],[23,29]]],[283,[[23,29]],[[23,29]]],[293,[[23,29]],[[23,29]]],[307,[[17,29]],[[17,29],[23,29]]],[311,[],[[23,29]]],[313,[],[[23,29]]],[317,[],[[23,29]]],[337,[],[[23,29]]]]))throw Error("prime exceptions");
```
