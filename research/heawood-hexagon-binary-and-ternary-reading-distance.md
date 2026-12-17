# The Heawood hexagon read code in characteristics two and three

The [eight-Fano-system audit](https://github.com/eliottcassidy2000/math/blob/389ff48f45551314c90063e1b4d81598b2587c43/research/heawood-hexagon-real-audit-eight-disjoint-fano-systems.md) identifies the 28 hexagons with edges of K₈ and gives real distance four. The code of **read values**, not the quotient of input lengths by invisible phases, varies at the exceptional primes from [the saturation theorem](https://github.com/eliottcassidy2000/math/blob/ed481d40dc57358a52904944bdf9135f047c7a03/research/heraclitus-heawood-hexagon-integral-saturation-cut-and-constant.md).

- In characteristic two the image has dimension eight, distance **eight**, and weight enumerator
  `1 + 21 z^8 + 42 z^12 + 108 z^14 + 56 z^16 + 28 z^18`.
  Its 21 smallest nonzero vectors are exactly the reads made by a single flag. One can correct three arbitrary erroneous binary hexagon readings or seven known erasures of read values; the cut ambiguity of the input flags still needs separate calibration.
- In characteristic three the image has dimension 20 and distance **four**. Exactly **84** four-sets can erase a nonzero codeword, consisting of 42 four-cycles and 42 perfect matchings in the eight-system graph. In every larger prime characteristic, the real list of 315 supports persists.

## Exact ternary check

Label the eight systems 1 through 8 in the order of the published table. Retain the equal-vertex-total equations. Add a single check
```
 sum on 45 18 26 37 35 28 17 46  minus sum on 67 23 14 58 = 0 (mod 3).
```
It vanishes on all 21 flag columns (or, equivalently, all 21 pair columns since their change of coordinates is invertible mod 3). It is independent of the equal-total equations: for example some alternating four-cycle fails it. The seven equal-total constraints have rank seven in odd characteristic: the unsigned incidence matrix of K₈ has independent rows since a relation would require opposite coefficients on every triangle. Thus the extra check cuts the dimension to 20, which agrees with the known rank, and the tests are complete. The support classification in odd characteristic is identical to the real one *before* the extra check: nonzero common total at size four requires a perfect matching, and common total zero requires an alternating four-cycle because a triangle cannot balance in odd characteristic. Testing just those 315 vectors gives the counts above.

## Exact binary check and small reproducible enumeration

The tree complement gives a basis for the eight-dimensional output: a combination supported on the eight non-tree flags cannot be a nonzero cut, since it is zero on the spanning tree. Enumerate its 256 combinations, no linear reconstruction of the 13-dimensional cut kernel required. Both checks can be reproduced by the following code using the eight lists in the linked paper. Zero-based K₈ indices are used internally.
```js
function audit(systems) {
 const T=[...new Set(systems.flat())].sort();
 const lab=T.map(t=>systems.flatMap((s,i)=>s.includes(t)?[i]:[]));
 const ix=(i,j)=>lab.findIndex(a=>a[0]===Math.min(i,j)&&a[1]===Math.max(i,j));
 const flags=[];
 for(let a=1;a<=7;a++)for(let b=a+1;b<=7;b++){
  const c=a^b;if(c>b)for(const p of [a,b,c])flags.push([[a,b,c].join(""),p]);
 }
 const cols=flags.map(([l,p])=>T.map(t=>{
  const s=[...t].map(Number);
  return +s.some(a=>a===p&&s.some(b=>a!==b&&[a,b,a^b].sort((x,y)=>x-y).join("")===l));
 }));
 const par=Array.from({length:14},(_,i)=>i), lines=[...new Set(flags.map(f=>f[0]))];
 const root=i=>par[i]===i?i:root(par[i]), basis=[];
 flags.forEach(([l,p],j)=>{const a=root(p-1),b=root(7+lines.indexOf(l));
  if(a===b)basis.push(cols[j]);else par[a]=b;});
 const hist={};for(let mask=0;mask<1<<basis.length;mask++){
  const w=T.filter((_,i)=>basis.reduce((b,v,j)=>b^((mask>>j&1)*v[i]),0)).length;
  hist[w]=(hist[w]||0)+1;
 }
 const pos=new Set("45 18 26 37 35 28 17 46".split(" ")), neg=new Set("67 23 14 58".split(" "));
 const check=lab.map(v=>{const a=v.map(x=>x+1).join("");return +pos.has(a)-+neg.has(a);});
 if(cols.some(v=>v.reduce((b,x,i)=>b+x*check[i],0)%3))throw Error("invalid check");
 let cycles=0,matchings=0;
 for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)for(let c=b+1;c<8;c++)for(let d=c+1;d<8;d++)
  for(const v of [[a,b,c,d],[a,b,d,c],[a,c,b,d]])
   cycles+=+(v.reduce((s,x,i)=>s+(i%2?-1:1)*check[ix(x,v[(i+1)%4])],0)%3===0);
 function match(v,sum){
  if(!v.length){matchings+=+(sum%3===0);return;}
  for(let j=1;j<v.length;j++)match(v.slice(1).filter((_,i)=>i!==j-1),sum+check[ix(v[0],v[j])]);
 }
 match(Array.from({length:8},(_,i)=>i),0);
 return {hist,cycles,matchings};
}
```

The binary distance increase and the ternary 42+42 count concern finite readout only, not a prime-pair estimate.
