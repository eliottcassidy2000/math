# Eight sites: the centered 57-clock and the fixed-point correction

The [all-multiplicity torsion theorem](https://github.com/eliottcassidy2000/math/blob/74c13ea0b50052177372d85c466154347884cc42/research/gilbreath-crown-multiplier-torsion-exclusion-all-multiplicities.md) supplies the multiplier 7 at shore size 8. The smallest possible group order is 8²−8+1=57, and at that order C=A, so the shore is a planar difference set. This is the classical [Singer construction at order 7](https://doi.org/10.1090/S0002-9947-1938-1501951-4). The literal centered census on that clock is one affine class.

In C57 the multiplier 7 fixes 0,19,38 and has eighteen 3-cycles, so the orbit split is 1+1+3+3. A centered solution is obtained by translating {0,19,1,7,49,23,47,44} so its sum is zero. Use the replay below for the exact centered representative: translating a shore by t changes its sum by 8t. There are 36 invariant shores and 12 centered ones. The latter are exactly the unit multiples of the centered representative, with multiplier stabilizer of order 3.

```js
const N=57,seen=new Set,O=[];
for(let x=0;x<N;x++)if(!seen.has(x)){let a=[],y=x;do{a.push(y);seen.add(y);y=7*y%N}while(y!==x);O.push(a)}
const F=O.filter(x=>x.length===1),T=O.filter(x=>x.length===3),good=[];
for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++)
for(let k=0;k<T.length;k++)for(let l=k+1;l<T.length;l++){
 let A=[...F[i],...F[j],...T[k],...T[l]],D=new Set;
 for(let a of A)for(let b of A)if(a!==b)D.add((a-b+N)%N);
 if(D.size===N-1)good.push(A);
}
const zero=good.filter(A=>A.reduce((a,b)=>a+b,0)%N===0);
const id=A=>A.slice().sort((a,b)=>a-b).join(',');
const mult=new Set;
for(let u=1;u<N;u++)if(u%3&&u%19)mult.add(id(zero[0].map(a=>a*u%N)));
if(good.length!==36||zero.length!==12||mult.size!==12||zero.some(a=>!mult.has(id(a))))throw Error("census");
console.log(zero[0]);
```

Do not use the odd-shore partition sieve unchanged. A fixed point of multiplier 7 can have order 3, not just order 1; allow any multiplicity of length-one parts subject to the fixed subgroup capacity. In the elementary-divisor sieve for even shore 8, take partitions with part sizes at least one, allow representative orders {1,3} at part size one, replace 2 by 7 in the order and orbit compiler, require gcd(representative order,56)=1, and retain N≡1 mod8 and the complementary orbit budget. This leaves 46 necessary group/partition rows at 24 orders (including 57); it does not assert any other row is realizable. The even-shore case lacks the odd-shore doubling argument that would force the minimal clock globally.
