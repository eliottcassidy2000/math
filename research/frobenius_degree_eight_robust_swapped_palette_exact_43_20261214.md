# Degree-eight swapped banks: exactly 43 labels after one noncore erasure

We use the [degree-eight unpunctured minimum 31](https://github.com/eliottcassidy2000/math/blob/71b32b5e4fae96cc431c6ec61c697ab6a3bf08d6/research/frobenius_equivariant_marked_bank_obstruction_and_exact_palettes_20261214.md) and the [interleaved normal-basis construction](https://github.com/eliottcassidy2000/math/blob/2c069285b6abbe0687474e2af2c573164f838254/research/frobenius_two_bank_interleaved_normal_basis_exact_erasure_20261214.md), which gave the general upper bound 59 at degree eight. The exact value is **43**. A known one-label deletion outside the three nonzero F₄ marks is allowed; the post-deletion decoder may be reselected but must remain equivariant.

A stable palette contains the three protected labels. Its other orbits have length four (three possible orbits) or eight (thirty possible). It must contain an eight-orbit to leave F₁₆, and deleting one of those labels rules out using the whole orbit. The surviving palette needs at least 31 labels; the original therefore needs at least 39. All candidate sizes are 3 mod 4. Size 39 would require all three four-orbits and exactly three eight-orbits, from 3+4a+8b=39 and a≤3. After an eight-orbit deletion there would be the full F₁₆^× and two eight-orbits. **No pair of eight-orbits works:** the exact replay tries all 435 unordered pairs. This rules out 39.

For the upper bound, identify a Frobenius normal basis with eight binary positions, with φ cyclic rotation of their integer mask. Use the protected core (85,170,255) plus the orbits with minimum masks 17,19,31,61,119,127. Those have lengths 4,8,8,8,4,8 respectively, totaling 43 with the core. After deleting any one of the six orbits, all even-degree subfield sum tests (degrees 2,4,8) pass. The odd subfield test is just degree one and is protected by the core. Thus the literal one-label erasure classification is exact for the marked two-bank model. It neither realizes a directed-involution automorphism nor establishes a global absolute shtuka.

```js

function certify8(){
 let E=8,N=256,rot=(x,d)=>(x<<d&255)|(x>>(8-d));
 let s=new Uint8Array(N),O=[],B=[],P=[];
 for(let x=1;x<N;x++)if(!s[x]){let z=[];for(let y=x;!s[y];y=rot(y,1)){s[y]=1;z.push(y);}if(z.length<=2)P.push(...z);else if(z.length===4)B.push(z);else O.push(z);}
 const mini=(x)=>Math.min(...x);
 const viable=(S)=>{
  for(let d of [2,4,8]){
   let a=S.filter(x=>rot(x,d%e_const)===x);
   let b=new Uint8Array(N);b[0]=1;let v=1;for(let i=0;i<a.length;i++)for(let j=0;j<i;j++){let k=a[i]^a[j];if(!b[k]){b[k]=1;v++;}}
   if(v!==1<<d)return false;
  }
  return P.length===3;
 };let e_const=8;
 let allB=P.concat(...B),validPair=Array.from({length:O.length},()=>[]),numPairs=0,tri=0;
 for(let i=0;i<O.length;i++)for(let j=i+1;j<O.length;j++)if(viable(allB.concat(O[i],O[j]))){validPair[i].push(j);numPairs++;}
 for(let i=0;i<O.length;i++)for(let j of validPair[i])for(let k of validPair[j])if(validPair[i].includes(k))tri++;
 const reps=[17,19,31,61,119,127],orbs=B.concat(O).filter(w=>reps.includes(mini(w)));
 let witness=orbs.map((_,i)=>viable(P.concat(...orbs.filter((_,j)=>i!==j))));
 return {short:B.length,long:O.length,numPairs,tri,repCount:orbs.reduce((a,v)=>a+v.length,3),witness};
}

const z=certify8();
if(z.short!==3||z.long!==30||z.numPairs||z.repCount!==43||z.witness.length!==6||!z.witness.every(Boolean))throw Error(JSON.stringify(z));
console.log(z);
```
