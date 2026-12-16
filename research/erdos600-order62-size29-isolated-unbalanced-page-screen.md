# Isolated 62-vertex page: small shores through 13 excluded

This transfers the [61-vertex replay](https://github.com/eliottcassidy2000/math/blob/a3f80e8916b6e0e6bf07bc69cbe14f731a65e9e3/research/erdos600-order62-size29-one-exterior-excluded.md) to sizes (a,33−a,29). In the same cap-two model, a board beating 648 has a≥14, sorting the other two shores. The cases a=14,15,16 are not certified here.

Local screen rejects a≤8. Remaining checkpoint rows are (a; anchored, one-axis, lean, directional, overlap):
```
9   0     0    0  0 0
10  4     0    0  0 0
11  2018  268  0  0 0
12  5881  4027 0  0 0
13  9597  8108 465 7 0
```

Run the [existing reserve replay](https://github.com/eliottcassidy2000/math/blob/3e303fea6c96feb1a354ef672292cb3fb9628ff1/research/erdos600-order62-size30-minimum-hole-reserve-replay.js) unchanged through the definition of F, then use this driver (inside a function or Node CommonJS wrapper). This uses the existing bound and verified rational-price method; it does not infer realizability for any surviving record.
```js

let tally=[];
for(let a=1;a<=13;a++){
 const b=33-a,c=29,lim=648;
 if(local(a,b,c)<=lim)continue;
 records.length=0;anchored(a,b,c,lim);
 const count=[records.length,0,0,0,0],outs=[];
 for(const w of records){
  const [a,b,c,x,U,V,E,J]=w;
  if(!F.every(fn=>fn(w)>lim&&fn([b,a,c,x,V,U,E,J])>lim))continue;count[1]++;
  if(LPleanPlain(w)[0]<=lim)continue;count[2]++;
  if(LPlean(w)[0]<=lim)continue;count[3]++;
  if(LP(w)[0]<=lim)continue;count[4]++;
  const T=dual(w,lim,true),dm=deriveMin(w,T);
  if(!dm)continue;
  const [mins]=dm,z=LP(w,minType(w,T,mins),-1,-1,mins)[0];
  outs.push([w,mins,z]);
 }
 tally.push([a,count,outs.length,outs.reduce((n,x)=>Math.max(n,x[2]),0),outs.filter(x=>x[2]>lim)]);
 console.log(JSON.stringify(tally.at(-1)));
}
return tally;
```
