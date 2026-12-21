# Floating the old wheel recovers one guard, but the crown ceiling stays 29

The [fixed-wheel bound](https://github.com/eliottcassidy2000/math/blob/4982af903a9fd85ff0730580378ead53e30dd660/research/euclid-gilbreath-cap-six-crown-additive-guard-ceiling.md) left two holes at ceiling 23. Free the root phases on all primes, subject to row-plus-column additivity and keeping every prescribed prime site. Each eleven-offset template forces root 1 modulo 3, 1 modulo 5, and odd parity. The phases at 7 and 11 can vary, leaving eleven extra sites per corner (99 total) after the 2,3,5 wheel.

Additive phases at 7,11,13,17,19,23 can cover 98 of the 99 sites but not all 99. The displayed witness misses only +48 at prefix 1, suffix 2. Ceiling 29 remains sharp by the original fixed-wheel construction. This complements [Hardy's all-root-phase prime scan](https://github.com/eliottcassidy2000/math/blob/48963cc6e0b2b5f1354b12b1b7473aee1e835759/research/hardy-gilbreath-crown-all-root-wheel-phases-20-billion.md): the ceiling concerns fixed divisibility witnesses, not actual primality.

The capacity certificate gauges the first row shift to zero, enumerates the other two row shifts, and independently intersects the three safety conditions for each column shift. For each union of masks at 7 and 11, project later masks to remaining holes. Adding the individual maximal cover counts gives safe pruning. After masks at 13,17,19, every surviving residual is bigger than the largest projected single mask of 23. Even the finer final-mask test is unnecessary.

```js
const A=[[0,6,10,22,28],[0,6,10,18,28],[0,6,18,22,28]],
B=[[28,36,46,52,60,66,78],[28,40,42,52,60,66,78],[28,40,46,52,60,66,78]];
const T=A.flatMap(a=>B.map(b=>[...new Set([...a,...b])]));
const E=T.map(t=>Array.from({length:40},(_,j)=>2*j).filter(o=>!t.includes(o)&&[3,5].every(p=>(1+o)%p)));
const P=[7,11,13,17,19,23],all=(1n<<99n)-1n;
const pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
const gen=(p,T,E)=>{const R=Array.from({length:p},(_,i)=>i), safe=T.map(t=>R.map(a=>t.every(o=>(a+o)%p))), v=E.map((h,c)=>R.map(a=>h.reduce((b,o,j)=>(a+o)%p?b:b|(1n<<BigInt(11*c+j)),0n))), D=new Map;
for(const a of R)for(const b of R){const cs=[0,1,2].map(j=>R.filter(c=>safe[j][c]&&safe[3+j][(a+c)%p]&&safe[6+j][(b+c)%p]).map(c=>[c,v[j][c]|v[3+j][(a+c)%p]|v[6+j][(b+c)%p]]));
for(const [c,x] of cs[0])for(const [d,y] of cs[1])for(const [e,z] of cs[2])D.set(x|y|z,[0,a,b,c,d,e]);}
return [...D];};
const D=P.map(p=>gen(p,T,E));
if(D.map(x=>x.length).join()!=="2,28,287,3294,14092,67761")throw Error("census");
for(const [a] of D[0])for(const [b] of D[1]){
 const U=all^(a|b),N=pop(U);
 const [C,F,G,H]=D.slice(2).map(ds=>[...new Set(ds.map(([x])=>x&U))].map(x=>[x,pop(x)]).sort((x,y)=>y[1]-x[1]));
 const c0=C[0][1],f0=F[0][1],g0=G[0][1],h0=H[0][1];
 if(c0+f0+g0+h0<N)continue;
 for(const [c,nc] of C){
  if(nc+f0+g0+h0<N)break;
  for(const [f,nf] of F){
   if(nc+nf+g0+h0<N)break;
   const Q=U^(c|f),q=pop(Q);
   if(q>g0+h0)continue;
   for(const [g,ng] of G){
    if(q>ng+h0)break;
    if(pop(Q&~g)<=h0)throw Error("need an actual final-mask test");
   }
  }
 }
}
const V=[[0,0,0,5,5,5],[0,0,0,7,9,7],[0,9,6,8,8,8],[0,0,0,9,15,9],[0,0,2,7,7,7],[0,0,0,6,16,10]];
const miss=T.flatMap((t,k)=>{
 const r=V.map((v,j)=>(v[Math.floor(k/3)]+v[3+k%3])%P[j]);
 if(t.some(o=>P.some((p,j)=>(r[j]+o)%p===0)))throw Error("prescribed site");
 return E[k].filter(o=>P.every((p,j)=>(r[j]+o)%p)).map(o=>[k+1,o]);
});
if(JSON.stringify(miss)!=="[[2,48]]")throw Error("98-site witness");
```
