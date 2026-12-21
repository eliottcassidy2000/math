# Seventeen is the exact all-wheel ambiguity ceiling at gap cap six

The [105-wheel one-switch theorem](https://github.com/eliottcassidy2000/math/blob/133135777cd01faf64e2ca5aba796576f52b0a5c/research/gauss-gilbreath-wheel105-three-symbol-one-switch.md) bounds every span-pinned, apex-pinned fiber by two. The [global cap-six run proof](https://github.com/eliottcassidy2000/math/blob/b8b482b76b89a9cd574b904c873112fb1aa2b28f/research/euler-gilbreath-cap3-largest-run-prime89.md) identifies the 18-gap marked-site ceiling. The exact cutoff for *two* words surviving simultaneously on any finite wheel is **17 gaps**.

At length 17 the 105-wheel has four two-word fibers. Their full unions have 19 sites, because each pair differs at exactly one interior site. Exactly two of the unions omit a residue at every prime. Both have translation class 16 modulo 105 and are these pairs:
```
32312313332313213   32312313332313231
32333133212313213   32333133212313231
```
Digits are half-gaps. For any finite wheel, pick the starting integer congruent to 16 modulo 105 and choose a residue avoiding the whole union at each further prime. The Chinese remainder theorem lets both words survive at the same start. This is the usual marked-set admissibility statement, not a consecutive-prime existence claim. The other two 17-gap unions fill mod 11. The sole 18-gap pair also fills mod 11, and no 105-wheel pair survives at 19.

```js
const Q=105,ok=x=>x%3&&x%5&&x%7;
let T=[];for(let r=1;r<Q;r++)if(ok(r))T.push({r,s:r,w:[],x:0,m:0,p:""});
let record=[];
for(let n=1;n<=19;n++){
 const U=[],F=new Map();
 for(let a of T)for(let g=1;g<=3;g++){
  const s=(a.s+2*g)%Q;if(!ok(s))continue;
  const b={...a,s,w:[...a.w,g],x:a.x+g,m:a.m|(g===2?1<<(n-1):0),p:a.m||g===2?a.p:a.p+g};
  U.push(b);const key=[b.r,b.x,b.m,b.p].join(",");
  if(!F.has(key))F.set(key,[]);F.get(key).push(b);
 }
 T=U;if(n<17)continue;
 const B=[...F.values()].filter(a=>a.length===2);
 const C=B.filter(a=>{
  const S=new Set([0]);for(const b of a){let x=0;for(let g of b.w)S.add(x+=2*g);}
  if(S.size!==n+2)throw Error("not a one-site switch");
  return [11,13,17,19].every(q=>new Set([...S].map(x=>x%q)).size<q);
 });
 record.push([n,B.length,C.length]);
 if(n===17&&C.map(a=>a.map(b=>b.w.join("")).join("/")).join(";")!==
 "32312313332313213/32312313332313231;32333133212313213/32333133212313231")
 throw Error("witnesses");
}
if(record.join()!=="17,4,2,18,1,0,19,0,0")throw Error("census");
```
