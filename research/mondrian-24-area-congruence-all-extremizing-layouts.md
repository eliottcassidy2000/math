# All extremizers in the 24-piece area-congruence ladder

This completes the equality cases in the [full parity-plus-area-congruence ladder](https://github.com/eliottcassidy2000/math/blob/23a4139df48f16476cf787a9183985ee1391b067/research/mondrian-24-area-congruence-ladder-and-final-pinning.md) and extends the [low-bit cut witnesses](https://github.com/eliottcassidy2000/math/blob/0c7039fcea029890f85f483393c06ca0d653254f/research/mondrian-24-parity-and-area-congruence-exact-dyadic-stability-ladder.md). Fix the same labeled contact diagram and outside box. Keep width and half-height parity and require each normalized area to agree with the published area modulo 2^e.

**There are exactly two distinct minimizers at every precision e=0,…,18.** They are the two signs of the same width-only cut move in each row below. No mixed-axis layout ties the optimum, including at the high bits where the local disjointness test no longer suffices. At e=19 the cited ladder already shows that no rival exists at any error.

| e | only moved vertical coordinates | increment, uniform on the set |
|---|---|---:|
| 0–1 | 5376, 7168 | ±2 |
| 2–3 | 9408, 11088, 12663 | ±2 |
| 4–6 | 6888 | ±2 |
| 7–9 | 12663 | ±2 |
| 10–18 | 12663 | ±2^(e−8) |

The replay takes the published endpoint filter and enumerates the **equality cap** rather than the predecessor cap. For each of the nineteen precisions propagation, followed by a single three-valued split, leaves exactly three singleton coordinate arrays: the two extrema and the unchanged arrangement. For each leaf independently verify that its actual raw area error is at most the cap; nonzero leaves must attain it. Both attaining signs preserve the strict original coordinate order, so they are layouts of the fixed contact diagram. The enumeration itself relaxes contact order, so it also rules out hidden mixed-axis winners in that larger model.

```js
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];

function exact(e,E){
const p=2**e,A=4435200,W=V.map(([a,b])=>b-a),Hh=H.map(([a,b])=>(b-a)/2),vert=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
const t=Array.from({length:24},()=>[]);
for(let k=-Math.floor(E/(2*p));k<=Math.floor(E/(2*p));k++){const N=A+k*p;
 for(let j=1;j*j<=N;j++)if(N%j===0)for(const x of j*j===N?[j]:[j,N/j]){const y=N/x;if(x>16128||y>6600)continue;
 for(let i=0;i<24;i++)if(!((x^W[i])&1)&&!((y^Hh[i])&1))t[i].push([(x-W[i])/2,(y-Hh[i])/2]);
}}
const cap=t.reduce((s,a)=>s+Math.max(...a.map(([x,y])=>x*y)),0);
for(let i=0;i<24;i++)t[i]=t[i].filter(([x,y])=>x*y>=-cap);
const X=vert(V),Y=vert(H),nv=X.length+Y.length;
const edge=V.map(([a,b],i)=>[X.indexOf(a),X.indexOf(b),Y.indexOf(H[i][0])+X.length,Y.indexOf(H[i][1])+X.length]);
const fixed=[0,X.length-1,X.length,nv-1];
const U=Array(nv).fill(Infinity);fixed.forEach(i=>U[i]=0);
for(let q=0;q<nv;q++)for(let i=0;i<24;i++)for(let d=0;d<=1;d++){const [a,b]=edge[i].slice(2*d,2*d+2),c=Math.max(...t[i].map(z=>Math.abs(z[d])));U[a]=Math.min(U[a],U[b]+c);U[b]=Math.min(U[b],U[a]+c);}
let calls=0;const hits=[];
function f(D,active){
 calls++;
 let changed=true;
 while(changed){changed=false;
 for(let i=0;i<24;i++){
  const [a,b,c,d]=edge[i],R=[new Set(),new Set(),new Set(),new Set()],L=[];
  for(const [x,y] of active[i]){const P=[],Q=[];
    for(const h of D[a])if(D[b].has(h+x))P.push(h);
    if(!P.length)continue;
    for(const h of D[c])if(D[d].has(h+y))Q.push(h);
    if(!Q.length)continue;
    L.push([x,y]);for(const z of P){R[0].add(z);R[1].add(z+x);}for(const z of Q){R[2].add(z);R[3].add(z+y);}
  }
  if(!L.length)return null;
  for(let j=0;j<4;j++)if(R[j].size<D[edge[i][j]].size){changed=true;D[edge[i][j]]=R[j];}
  active[i]=L;
 }}
 let x=-1;for(let i=0;i<nv;i++)if(D[i].size>1&&(x<0||D[i].size<D[x].size))x=i;
 if(x<0){const out=D.map(d=>d.values().next().value);hits.push(out);return null;}
 for(const z of D[x]){const Q=D.slice();Q[x]=new Set([z]);const v=f(Q,active.slice());if(v)return v;}
 return null;
}
const v=f(U.map(e=>new Set(Array.from({length:2*e+1},(_,j)=>j-e))),t);
return {e,E,calls,hits,x:X,y:Y};
}
function witness(e,E, G, move){
 const x=[...new Set(V.flat())].sort((a,b)=>a-b),S=new Set(G);
 if(x.some((v,i)=>i&&v+move*(S.has(v)?1:0)<=x[i-1]+move*(S.has(x[i-1])?1:0)))throw "order";
 const dev=V.map(([a,b],i)=>move*(+S.has(b)- +S.has(a))*(H[i][1]-H[i][0]));
 if(Math.max(...dev.map(Math.abs))!==E||dev.some(x=>x%2**(e+1)))throw "upper witness";
}

const cap=e=>e<=1?7920:e<=3?9216:e<=6?9600:11*2**(Math.max(e,9)+1);
for(let e=0;e<=18;e++){
 const {hits,x,y,calls}=exact(e,cap(e));
 const G=new Set(e<=1?[5376,7168]:e<=3?[9408,11088,12663]:e<=6?[6888]:[12663]);
 const expected=[-1,0,1].map(s=>[...x.map(v=>s*(G.has(v)?2**Math.max(0,e-9):0)),...y.map(()=>0)].join());
 if(calls!==4||hits.length!==3||hits.map(z=>z.join()).sort().join(";")!==expected.sort().join(";"))throw Error("extremizers");
 for(const q of hits){
  const X=x.map((v,i)=>v+2*q[i]),Y=y.map((v,i)=>v+4*q[x.length+i]);
  if(X.some((v,i)=>i&&v<=X[i-1])||Y.some((v,i)=>i&&v<=Y[i-1]))throw Error("order");
  const errors=V.map(([a,b],i)=>(X[x.indexOf(b)]-X[x.indexOf(a)])*(Y[y.indexOf(H[i][1])]-Y[y.indexOf(H[i][0])])-8870400);
  if(errors.some(a=>a%(2**(e+1)))||Math.max(...errors.map(Math.abs))!==(q.some(Boolean)?cap(e):0))throw Error("raw areas");
 }
}
```
