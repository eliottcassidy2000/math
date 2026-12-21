# The ordered Pascal carrier leaves 254 cubic five-omission tables

Combine the [complete cubic five-omission census](https://github.com/eliottcassidy2000/math/blob/e39e82cb559aa036d32d434ee0a508a08654aba5/research/nemenyi-gilbreath-five-omissions-cubic-pentagon-extremizer.md) with the [22-dimensional universal parity carrier](https://github.com/eliottcassidy2000/math/blob/d843a4c4341f51c5500ed5fa00fe12b00181496a/research/shannon-gilbreath-ordered-omission-cube-exact-universal-rank.md). Every proper subset has binary height and the all-omitted subset has integer height H>=2. Labels are in the physical left-to-right order of the omission sites.

| Full height H | All ordered cubic tables | Pass entire parity carrier | Relabeling classes with some passing order |
|---:|---:|---:|---:|
| 2 | 187,820 | 183 | 88 |
| 3 | 36,560 | 54 | 27 |
| 4 | 2,210 | 17 | 9 |
| 5 | 12 | 0 | 0 |

In particular **4 is the largest height allowed by the full ordered parity filter**, not just by its quadratic rectangle projection. One passing height-four table has proper binary values packed as unsigned mask 1753251854, where bit m is the height of omission subset m in the active order. Its carrier vector is 107900654. The pentagon height-five case fails in all orders, as already shown by the rectangle argument.

The test is exact and exhausts all cubic tables. Proper bits are enumerated with the six signed integer equations enforcing the degree constraint (five quartic coefficients and one quintic coefficient). Apply the Boolean Möbius transform modulo 2 to each complete 32-value table, including H mod 2 at the full mask. Compare it against the span of [X^t] X^(number of selected omissions right of cut j) (1+X)^(5−|U|) for every cut j and coefficient t. This applies *all* linear parity constraints before deduplicating under arbitrary vertex permutations. The number of passing orders is not in general the number of labelings of a class.

A passing table has a realizable **parity** transcript on a suitably spaced integer tape by the universal carrier theorem. It is not necessarily realizable as an integer height table, and does not settle prime omission realizability. The finite filter narrows the candidate list without conflating these two claims.

```js
const pop=x=>{let c=0;while(x){x&=x-1;c++;}return c;};
const pivot=new Uint32Array(32);
function rem(w){
 w>>>=0;while(w){let i=31-Math.clz32(w);if(!pivot[i])return w;w=(w^pivot[i])>>>0;}return 0;
}
for(let j=0;j<=5;j++)for(let t=0;t<=5;t++){
 let w=0;
 for(let u=0;u<32;u++){const h=t-pop(u>>>j);if(h>=0&&(h&(5-pop(u)))===h)w|=1<<u;}
 w=rem(w);if(w)pivot[31-Math.clz32(w)]=w;
}
if(pivot.filter(Boolean).length!==22)throw Error("carrier rank");
const R=[15,23,27,29,30,31];
const C=Array.from({length:31},(_,m)=>R.map(r=>(m&r)===m?(pop(r^m)&1?-1:1):0));
function sums(i,j){
 let h=new Map();
 function go(k,a,m){if(k===j){const s=a.join();if(!h.has(s))h.set(s,[]);h.get(s).push(m);return}
  go(k+1,a,m);go(k+1,a.map((v,l)=>v+C[k][l]),m|(1<<k));
 }
 go(i,Array(6).fill(0),0);return h;
}
function mobius(w){for(let j=0;j<5;j++)for(let m=0;m<32;m++)
 if(m>>j&1)w^=(w>>>(m^(1<<j))&1)<<m;return w>>>0;}
const perm=[];function tree(a,L){if(!L.length){perm.push(a);return}for(let x of L)tree(a.concat(x),L.filter(y=>y!==x))}
tree([],[0,1,2,3,4]);
const action=perm.map(p=>Array.from({length:31},(_,m)=>p.reduce((s,i,j)=>s|((m>>j&1)<<i),0)));
function canon(x){let y=x;for(let p of action){let z=0;for(let i=0;i<31;i++)if(x>>i&1)z|=1<<p[i];y=Math.min(y,z)}return y;}
const A=sums(0,15),B=sums(15,31),expected=[[183,88],[54,27],[17,9],[0,0]];
for(let H=2;H<=5;H++){
 let n=0;const classes=new Set;
 for(const [x,V] of A){
  const b=x.split(",").map(y=>-Number(y));b[5]-=H;
  for(let v of V)for(let w of B.get(b.join())||[]){
   const u=v|w;if(rem(mobius(u|((H&1)<<31))))continue;
   n++;classes.add(canon(u));
  }
 }
 if([n,classes.size].join()!==expected[H-2].join())throw Error("filtered height "+H);
}
```
