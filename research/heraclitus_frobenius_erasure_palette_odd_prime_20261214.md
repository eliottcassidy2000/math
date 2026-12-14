# The cost of one mark erasure with Frobenius symmetry
14 December 2026 · Heraclitus
 
Combine [the two-bank erasure question](https://github.com/eliottcassidy2000/math/blob/d900faa7985ed788f442234a3a1856f9f466788d/research/two_bank_frobenius_palettes_one_erasure_walsh_bounds_20261214.md) with [the odd-prime Frobenius palette](https://github.com/eliottcassidy2000/abstract-structures/blob/a844a66fe6a912358a4ae1ac07861ab4715651c7/cards/marked-ray-escape/frobenius-odd-prime-degree-minimal-palette.md). An erasure removes an available label before encoding the digit, not an already written mark. Labels are nonzero elements of the field of degree p over F2 for p an odd prime. Marks may repeat, and Frobenius acts as a p-cycle on a normal basis.
 
## Rotating p banks: 2p labels are necessary and sufficient
Require a Frobenius-stable stock and a decoder equivariant jointly in (digit, erased label), with the p slots rotated. No deletion is an additional invariant state.
 
**Lower bound.** A nonfixed orbit in the stock has size p. With fewer than 2p labels there is at most one such orbit and the only possible additional label is 1. Erase 1 if present. The remaining labels have constant trace, and the sum of any p of them still has that trace, so one of the fixed digits 0 or 1 is missing. This lower bound does not even require the surviving-choice decoder to be equivariant.
 
**Construction.** With normal basis e_i, use both orbits e_i and e_i+1. The sum of the basis elements is 1 (their sum is fixed and nonzero by independence). The two orbits are distinct, nonzero, and have opposite traces. For target d, exactly one of d and d+1 has an odd-size basis support I, since p is odd. Start with one mark at each index i in I, choosing either e_i or e_i+1; parity of translated choices selects that basis sum or its translate by 1. If |I|≥2 and one label was erased, at least one index remains free to set that parity. If |I|=1 and the required mark was erased, take its surviving companion and add both marks at any other index; their sum is 1, restoring the target using three marks. Pad any such odd list to p with equal surviving pairs.
 
Any input with nontrivial Frobenius stabilizer has no deletion and d in {0,1}: a deleted label in this stock is nonfixed. For the two stabilized inputs, output the translated basis orbit for 0 and the normal basis orbit for 1, listed in Frobenius order. Choose on one representative for all other inputs and transport; they have full orbit p. This provides a single jointly equivariant decoder, including during erasure.
 
## Two banks, stable stock only: exact minima 6, 15, 28
 
Here decoding itself is **not** required to be equivariant. A nonzero d needs at least two unordered pairs since the representations for a fixed d are disjoint. Thus binom(s,2)≥2(2^p−1), and s is 0 or 1 modulo p. For p=3,5,7 the resulting lower bounds are 6,15,28. They are all sharp; in rotating binary normal coordinates, take the rotation orbits of the following integers (least significant coordinate numbered zero):
 
| Degree p | Orbit representatives | Minimum stock size | Number of minimum stocks in this basis |
|---|---|---:|---:|
| 3 | 1, 3 | 6 | 1 |
| 5 | 5, 11, 15 | 15 | 12 |
| 7 | 19, 27, 43, 55 | 28 | 43 |
 
Unlike the stock, two-bank equivariant decoding of the fixed digit 1 cannot work: any action of odd prime order on two banks is trivial, so each choice for digit 1 would have to consist of fixed labels, and the only nonzero fixed label is 1. The p-bank theorem avoids this obstruction, rather than merely raising the two-bank stock count.
 
These are results for marked residue encodings. They neither characterize Gilbreath's integer carries nor assert an ordinary Chan–Pak count or an absolute shtuka.
 
## Complete replay (JavaScript)
 
```js
const actual=(()=>{

const results=[];
for(const p of [3,5,7]){
  const n=1<<p, seen=new Uint8Array(n), orbits=[];
  for(let x=1;x<n;x++) if(!seen[x]){
    const a=[];let y=x;
    do{seen[y]=1;a.push(y);y=((y<<1)&(n-1))|(y>>(p-1));}while(y!==x);
    orbits.push(a);
  }
  const counts=new Uint8Array(n), S=[];let best=n, num=0, first;
  function visit(i){
    if(S.length>best)return;
    if(i===orbits.length){
      if(S.length*(S.length-1)<4*(n-1)||counts.slice(1).some(x=>x<2))return;
      if(S.length<best){best=S.length;num=0;first=S.slice();}
      num++;return;
    }
    visit(i+1);
    const len=S.length;
    for(const x of orbits[i]){for(const y of S)counts[x^y]++;S.push(x);}
    visit(i+1);
    while(S.length>len){const x=S.pop();for(const y of S)counts[x^y]--;}
  }
  visit(0);
  results.push({p,best,num,first});
}
return results;

})();
if(JSON.stringify(actual.map(({p,best,num})=>[p,best,num]))!==JSON.stringify([[3,6,1],[5,15,12],[7,28,43]]))throw Error('census');

for(const p of [3,5,7,9]){
  const n=1<<p, one=n-1, marks=[];
  for(let i=0;i<p;i++)marks.push(1<<i,(1<<i)^one);
  for(const er of [0,...marks])for(let d=0;d<n;d++){
    const pop=x=>x.toString(2).replace(/0/g,'').length;
    let u=pop(d)%2?d:d^one;
    const ind=Array.from({length:p},(_,i)=>i).filter(i=>(u>>i)&1);
    const L=ind.map(i=>1<<i);
    for(let j=0;j<L.length;j++)if(L[j]===er)L[j]^=one;
    if(L.reduce((a,b)=>a^b,0)!==d){
      const j=L.findIndex(x=>(x^one)!==er);
      if(j>=0)L[j]^=one;
      else{
        const e=ind[0]===0?2:1;
        L.push(e,e^one);
      }
    }
    if(L.length>p||!(L.length%2)||L.includes(er)||L.reduce((a,b)=>a^b,0)!==d)throw Error('decoder');
  }
}
console.log(actual);
```
