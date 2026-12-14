# Three erasure charts, thirteen comparisons

For the six-tap 58-label cap-14 checksum, the [joint quadratic obstruction](https://github.com/eliottcassidy2000/math/blob/381edfd15613c45c51d767aa2676c942b6e30513/research/nemenyi_gilbreath_cap14_erasure_degree_gluing_20261214.md) has **exactly two minimal three-chart obstructions**: {no loss, loss at 78, loss at 90} and {no loss, loss at 3, loss at 165}. Every two charts admit a common joint quadratic. The shortest contradictory XOR uses **13 collision comparisons**, attained by the first triple; the other triple needs 15. Excluding the no-loss chart, at least four charts and **17 comparisons** are necessary, and achievable. This targets a polynomial that receives the loss marker, not [Fermat's nine comparisons for one fixed polarization](https://github.com/eliottcassidy2000/math/blob/5c25896817ed65d9be92b9944d8358e5d18eee23/research/fermat_gilbreath_cap14_polarized_quadratic_dual_20261214.md).

## Exact finite reduction

In each erasure chart, linear coefficients can vary independently (including the no-erasure chart: take its coefficients as the baseline). Quadratic coefficients must agree. An XOR certificate must therefore have zero net linear feature vector **in each chart separately**. After enumerating the subsets with that property, the only remaining features are the 15 pairwise products and the parity of the number of comparisons. For each resulting mask keep a cheapest local subset. Combine chart masks by XOR, adding costs, and look for the target consisting of parity 1 and no pair-product feature. This is necessary and sufficient by elementary row linear algebra. Duplicate equations within a chart can be discarded; no shortest witness uses two identical equations. The exhaustive replay thus certifies minimality in both metrics without a full power-set search across all charts.

For the shortest witness, here are the observed six-bit word masks, with the bit order defined by taps 3,4,78,90,165,166 and the first tap least significant. The left column is the tap ID erased.

| Erasure | Comparisons |
| --- | --- |
| None | (61,19), (1,49), (49,55), (61,55), (43,55), (59,54), (16,19) |
| 78 | (1,49), (19,59), (43,51) |
| 90 | (49,55), (51,54), (16,19) |

The projected linear difference XOR vanishes separately on each row of the table; the quadratic masks XOR to zero in total, yet there are thirteen comparisons. This is a finite compatibility obstruction in the spirit of the [joint tame-return character test](https://github.com/eliottcassidy2000/abstract-structures/blob/e2b49b797d50019b25a4efde01f17e8670359c2c/abstract-concepts/frobenius-joint-tame-return-character-and-digit-budget.md), not a Frobenius descent theorem, prime occurrence guarantee, or wall bound.

## Replay

Use the enumerator and the code that forms X, E from the [original joint-degree replay](https://github.com/eliottcassidy2000/math/blob/381edfd15613c45c51d767aa2676c942b6e30513/research/nemenyi_gilbreath_cap14_erasure_degree_gluing_20261214.md); stop before `const core=`. Append:

```js

const taps=[3,4,78,90,165,166], A=[-1,...taps], rows=[], raw=[];
const f=(w,k)=>{
 let b=0n,j=0;
 for(let m=1;m<64;m++)if(m.toString(2).replace(/0/g,"").length<=2){if((w&m)===m)b|=1n<<BigInt(j);j++;}
 return b|(k<0?0n:BigInt(w)<<BigInt(21+6*k));
};
for(let i=0;i<A.length;i++)for(let j=0;j<E.length;j++){
 const z=a=>taps.reduce((v,p,h)=>v|((p===A[i]?0:X[a][p])<<h),0), [u,v]=E[j].map(z);
 const q=f(u,i-1)^f(v,i-1);
 if(!rows.includes(q)){rows.push(q);raw.push([A[i],j,u,v]);}
}

const groups=A.map(e=>raw.filter(a=>a[0]===e));
function code(u,v){
 let q=1<<15,t=0;
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++,t++){
  let m=(1<<i)|(1<<j);
  if(((u&m)===m)!==((v&m)===m))q|=1<<t;
 }return q;
}
function solve(gs){
 let dp=new Map([[0,[]]]), sizes=[];
 for(const g of gs){
  const M=new Map();
  for(let i=0;i<1<<g.length;i++){
   let z=0,q=0,C=[];
   for(let j=0;j<g.length;j++)if(i>>j&1){const [e,k,u,v]=g[j];z^=u^v;q^=code(u,v);C.push(g[j]);}
   if(z)continue;
   if(!M.has(q)||M.get(q).length>C.length)M.set(q,C);
  }
  const next=new Map();
  for(const [x,A] of dp)for(const [y,B] of M){
   const z=x^y; if(!next.has(z)||next.get(z).length>A.length+B.length) next.set(z,[...A,...B]);
  }
  dp=next;sizes.push([M.size,next.size]);
 }
 return [sizes,dp.get(1<<15)??null];
}

const assert=x=>{if(!x)throw Error("dual certificate mismatch")};
assert(rows.length===75);
assert(solve(groups)[1]?.length===13);
assert(solve(groups.slice(1))[1]?.length===17);
assert(new Set(solve(groups.slice(1))[1].map(v=>v[0])).size===4);
const triples=[];
for(let m=1;m<128;m++){
 const gs=groups.filter((_,i)=>m>>i&1);
 if(gs.length>3)continue;
 const cert=solve(gs)[1];if(!cert)continue;
 assert(gs.length===3);
 triples.push([gs.map(g=>g[0][0]),cert.length]);
}
assert(JSON.stringify(triples)===JSON.stringify([[[-1,78,90],13],[[-1,3,165],15]]));
console.log(solve(groups)[1],solve(groups.slice(1))[1],triples);
```
