# Restricted old-primitive price after adding a prime to the wheel

In the fixed half-span 625 frame rooted at x congruent to 527 modulo 1155, start with the old cap-five, depth-four primitive catalog through local span 39. Keep each literal old group and its full marked endpoints, delete branches hitting an added prime p, and give the group its **remaining** cardinality. Ordinary connectors may now have half-gaps up to c, and every point on them must also be legal mod p. Thus raising the carrier cap costs no branch freedom inside a tile, but can make previously incompatible incoming histories connect.

| Added prime | Cap-five, only endpoints and tiles checked mod p | Full cap 5 | Full cap 6 | Full cap 7 | Full cap 8 |
|---:|---:|---:|---:|---:|---:|
| 13 | 1,572,864 | no carrier | no carrier | 147,456 | 221,184 |
| 17 | 14,155,776 | no carrier | 393,216 | 442,368 | 1,769,472 |
| 19 | 31,850,496 | no carrier | **5,308,416** | **5,308,416** | **5,308,416** |
| 23 | 56,623,104 | no carrier | 4,718,592 | 7,077,888 | 7,077,888 |

These are *maxima over the actual root phase*, not independent best prices at each tile. In particular the cap-five mod-19 relaxation optimizes at root phase 8, whereas all three feasible mod-19 optima above occur uniquely at phase 18. All these phase-18 optima use 112–151, 382–400 and 492–520; 235–256 occurs in some but not all. That is the gap between the [minimal six-window phase obstruction](https://github.com/eliottcassidy2000/math/blob/4543ade907b3d041afcde0851f40983858ec05e2/research/littlewood-gilbreath-wheel1155-six-window-minimal-mod19-obstruction.md) and the [joint cap-five tariff](https://github.com/eliottcassidy2000/math/blob/47e34e86f6b27129cbfdfc75604761a5eb09bf15/research/gauss-gilbreath-wheel1155-joint-price-arity-tiers.md): reoptimizing the actual legal connectors changes the common phase and loses more than merely deleting one compulsory window. One surviving branch of a group can always be played as its ordinary moves, so groups with cardinality below two can be dropped without changing the maximum.

This is an *old-catalog* optimum. It neither bounds all new primitive groups upward nor implies primality or exact consecutive-prime realization. It gives a lower bound for the maximum multiplicity of the complete observation at the specified carrier cap: along the winning marked packing the available tile choices glue independently.

## Replay

Use [Euler's pinned replay](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md) through the construction of P, raising local cutoff from 18 to 39. Then append the following. Once a phase is pinned the fold register and physical position make future contributions independent of the incoming path, so only the maximum product and occurrence masks at ties need be stored.

~~~js

const target=["112-151","235-256","277-295","340-361","382-400","492-520"];
const G=new Map();
for(const g of P){const i=g.start.join();let a=G.get(i);if(!a)G.set(i,a=[]);a.push({...g,paths:g.paths.map(w=>{let k=g.from;return [...w].map(c=>k+=+c);}),ix:target.indexOf(g.from+"-"+g.to)});}
function lifted(p,r,cap,carried){
 if(!r||(r+1250)%p===0)return [0n,0,0];
 const A=Array.from({length:626},()=>new Map);
 const good=s=>(r+2*s)%p!==0;
 function put(s,e,a,f,u){const key=e.join(),old=A[s].get(key);if(!old||old[0]<a)A[s].set(key,[a,f,u]);else if(old[0]===a){old[1]&=f;old[2]|=u;}}
 const ok=x=>x%3&&x%5&&x%7&&x%11;
 function init(s,E,k){if(k===4){put(s,E,1n,0,0);return;}
 for(let g=1;g<=cap;g++){let n=s+g;if(ok(527+2*n)&&(!carried||good(n))){let a=[g],x=g;for(let y of E)a.push(x=Math.abs(x-y));init(n,a,k+1);}}}
 init(0,[],0);
 for(let s=0;s<625;s++)for(const [key,[a,f,u]] of A[s]){
  const E=key.split(",").map(Number),q=(527+2*s)%W;
  for(let g=1;g<=cap;g++){let n=s+g;if(n>625||!ok(527+2*n)||(carried&&!good(n)))continue;
    let H=[g],x=g;for(const y of E)H.push(x=Math.abs(x-y));H.pop();put(n,H,a,f,u);
  }
  if(!good(s))continue;
  for(const g of G.get([q,...E].join())||[]){
   const c=g.paths.filter(w=>w.every(good)).length;
   if(c<2)continue;
   const bit=g.ix>=0?1<<g.ix:0;
   put(g.to,g.end.slice(1),a*BigInt(c),f|bit,u|bit);
  }
 }
 let best=0n,F=0,U=0;
 for(const [v,f,u] of A[625].values()){if(v>best){best=v;F=f;U=u;}else if(v===best){F&=f;U|=u;}}
 return [best,F,U];
}
const want=[
 [13,1572864,0,0,147456,221184],
 [17,14155776,0,393216,442368,1769472],
 [19,31850496,0,5308416,5308416,5308416],
 [23,56623104,0,4718592,7077888,7077888],
];
for(const [p,...row] of want) {
 let j=0;
 for(const [cap,full] of [[5,false],[5,true],[6,true],[7,true],[8,true]]) {
  let B=0n,A=[];
  for(let r=1;r<p;r++){
   let [a,f,u]=lifted(p,r,cap,full);
   if(a>B){B=a;A=[];}
   if(a===B&&a)A.push([r,f,u]);
  }
  if(B!==BigInt(row[j++]))throw Error(p+":"+cap);
  if(p===19&&full&&cap>=6&&JSON.stringify(A)!=="[[18,49,51]]")throw Error("phase and seams");
 }
}
~~~
