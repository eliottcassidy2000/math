# Seven wheel primes force a large composite scale for wide sharp tents

Extend the [five-prime hitting-set test](https://github.com/eliottcassidy2000/each-problem/blob/edd20c9b9c390c390fb87ac53ced6b48bad843f3/gilbreath/large-sharp-tents-five-prime-hitting-set.md) with wheels involving 23 and 29. Let the tent-width parameter be \(q\), assume all labels exceed 29, and suppose the scale \(s\) is coprime to 15. At \(q\ge252\), **at least six of \(7,11,13,17,19,23,29\) divide \(s\)**, forcing \(s\ge7{,}436{,}429\). For a prime width parameter the first applicable \(q\) is 257. The span is then at least **493,079,862,308**. This is a necessary condition, and says nothing about actual realization or the scale branch divisible by 3 or 5.

## Pair certificates and the exact weighted cover

For each pair \((a,b)\) whose unit wheel \(15ab\) has no surviving tent at \(q\), at least one of \(a,b\) must divide \(s\). The new exact cutoffs are:

| Pair | Last complete tent | First empty rising frontier |
|---|---:|---:|
| 7,23 | 31 | 37 |
| 11,23 | 50 | 52 |
| 13,23 | 100 | 144 |
| 17,23 | 123 | 178 |
| 19,23 | 154 | 232 |
| 7,29 | 31 | 37 |
| 11,29 | 50 | 52 |
| 13,29 | 109 | 144 |
| 17,29 | 130 | 202 |
| 19,29 | 220 | 288 |
| 23,29 | 251 | 349 |

Each last complete tent is checked with a common sign sequence by the [bitset reflection transfer](https://github.com/eliottcassidy2000/each-problem/commit/d226846c170f324f731564dec978ef5358690a3d); the two middle observations must have the same half-gap. Continue until the rising frontier empties, so the last successful width is certified over all widths, not just a prefix. Unit roots require all labels to avoid zero because the labels exceed the tested wheel primes.

The weighted hitting set has these jumps (the thresholds mean “from this width onward”). The bounds are sharp for the listed necessary graph constraints, not necessarily for jointly attainable scales.

| Starting \(q\) | At least this many of the seven primes | Least product consistent with the tests |
|---:|---:|---:|
| 26 | 1 | 7 |
| 44 | 2 | 77 |
| 61 | 3 | 1,001 |
| 124 | 4 | 17,017 |
| 155 | 5 | 323,323 |
| 252 | 6 | 7,436,429 |

For the span bound, write the positive half-gaps as \(m+sz_i\) with \(\min z_i=0\) and \(m\ge1\). Then \(q(q+1)=\sum_i|z_{i+1}-z_i|\le2\sum_i z_i\), since the prescribed absolute steps are \(0,1,\ldots,q,q,\ldots,1,0\). The full span is thus at least \(s q(q+1)+2(2q+3)\).

## Exact replay

```js
function lattice(ps,B){
 const P=ps.reduce((a,b)=>a*b,1),one=1n,mask=(one<<BigInt(P))-one;
 let units=0n;
 for(let j=P-1;j>=0;j--) units=(units<<one)|BigInt(+ps.every(p=>j%p));
 const neg=Array.from({length:P},(_,v)=>(P-v)%P);
 const shift=Array.from({length:P},(_,v)=>BigInt(2*v%P)), rest=shift.map(x=>BigInt(P)-x);
 const rot=(x,v)=>((x<<shift[v])|(x>>rest[v]))&mask;
 const init=Array.from({length:P},(_,v)=>{const b=rot(units,v);return units&b&rot(b,v)});
 let F=init, G=new Array(P), last=0, gone=0, equalAt=0, misses=[], sample=[];
 let prev=init;
 for(let j=1;j<=B;j++){
  const h=j%P;
  let hit=false,nonzero=0;
  for(let v=0;v<P;v++){
   let a=v+h,b=v-h;if(a>=P)a-=P;if(b<0)b+=P;
   G[v]=rot(F[a]|F[b],v)&units;
   if(G[v])nonzero++;
  }
  for(let v=0;v<P;v++)if(G[v]&rot(G[neg[v]],v)){hit=true;break;}
  if(hit)last=j;else misses.push(j);
  if(j%25===0||j===B)sample.push([j,nonzero,hit]);
  if(!nonzero){gone=j;break;}
  if(j%P===0){
   const same=G.every((x,i)=>x===prev[i]);
   if(same){equalAt=j;break;}
   prev=G.slice();
  }
  [F,G]=[G,F];
 }
 return {P,last,gone,equalAt,misses,sample};
}
const fresh=[[7,23,2415,31,37,0],[11,23,3795,50,52,0],[13,23,4485,100,144,0],[17,23,5865,123,178,0],[19,23,6555,154,232,0],[7,29,3045,31,37,0],[11,29,4785,50,52,0],[13,29,5655,109,144,0],[17,29,7395,130,202,0],[19,29,8265,220,288,0],[23,29,10005,251,349,0]];
for(const [a,b,P,last,gone,rep] of fresh){
 const v=lattice([3,5,a,b],gone);
 if(v.P!==P||v.last!==last||v.gone!==gone||v.equalAt!==rep)throw Error([a,b,v]);
}
const old=[[7,11,25],[7,13,31],[7,17,31],[7,19,31],[11,13,43],[11,17,43],[11,19,50],[13,17,60],[13,19,70],[17,19,130]];
const edges=old.concat(fresh.map(([a,b,P,last])=>[a,b,last]));
const primes=[7,11,13,17,19,23,29], solo=[[7,31],[11,50],[13,134]];
const minima=q=>{
 let minS=Infinity,minN=Infinity;
 for(let m=0;m<128;m++){
  const has=p=>Boolean(m&(1<<primes.indexOf(p)));
  if(solo.some(([p,last])=>q>last&&!has(p))||edges.some(([a,b,last])=>q>last&&!has(a)&&!has(b)))continue;
  const V=primes.filter(has);
  minS=Math.min(minS,V.reduce((s,p)=>s*p,1));minN=Math.min(minN,V.length);
 } return [minN,minS];
};
let jumps=[];for(let q=1;q<=252;q++){const z=minima(q);if(q===1||String(z)!==String(minima(q-1)))jumps.push([q,...z]);}
if(JSON.stringify(jumps)!==JSON.stringify([[1,0,1],[26,1,7],[44,2,77],[61,3,1001],
[124,4,17017],[155,5,323323],[252,6,7436429]]))throw Error(JSON.stringify(jumps));
```