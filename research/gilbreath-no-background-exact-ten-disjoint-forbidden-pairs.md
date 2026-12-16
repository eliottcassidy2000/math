# Exactly ten disjoint forbidden pairs without background

Use the common width-eight prefix, alternating letter 1 and full letter 5, with C,K positive even, 0<C<3K, C≡K≠0 mod 3. A set of optional third branches is admitted iff its union with the prefix omits a residue at every prime. There are no compulsory background branches. Consider the complex whose only minimal nonfaces are J disjoint pairs.

**The exact maximum is J=10, even if the upper bound allows both masks while every branch in the construction is full.** This sharpens the [universal-with-background construction](https://github.com/eliottcassidy2000/abstract-structures/blob/0bba346d408ae9381ba0b494ab9ec793b0d8b1e2/abstract-concepts/gilbreath-wheel-realizes-all-finite-admissibility-complexes.md) and the finite-prime obstruction for disjoint pairs. The analogous purely graph test overestimates capacity at three primes.

## Why the census is exhaustive

A pair fills a wheel only at p≤33, by the total number of addresses. At 2 and 3 these masks leave a common hole. If K=0 mod p, all traces are equal and a pair cannot be a minimal obstruction. Otherwise divide coordinates by K and run all c=C/K mod p, including zero. By CRT, either mask can have any letter residue at each p>3. Compute the prefix and every third trace. Keep its nonempty omission set; remove duplicate omission sets because two branches of different disjoint forbidden pairs with the same set could be swapped to make a forbidden cross-pair.

At one prime assign some of the prescribed pairs to be witnessed there. Candidate edges have disjoint omission sets. They must form an induced matching in that conflict graph, but more is necessary: an arbitrary transversal taking one endpoint from each chosen pair must retain a common hole. This is exactly the additional test enforced by the replay below. Conditions are hereditary, so once one transversal fails, no superset of pairs can qualify.

The maximum number of assigned pairs by prime, with both masks, is 0,0,1,2,3,2,2,0,0 at 5,7,11,13,17,19,23,29,31 respectively. Full-only attains the same maxima. The weaker induced matching test gives 0,0,1,3,7,4,2,0,0 with both masks. Each global pair needs at least one witness prime, so the exact local caps imply an upper bound of ten.

## Simultaneous realization

Use visible pairs assigned to independent primes, with these full letter residues (and normalized prefix ratios c):
```
p=11, c=0: (1,3)
p=13, c=8: (0,10), (3,7)
p=17, c=8: (0,1), (7,11), (8,10)
p=19, c=0: (1,6), (8,11)
p=23, c=2: (3,13), (5,20)
```
At a prime where a branch has no assignment, set its letter to −c: the full mark is zero in that wheel, so the branch adds no point. Choose positive even C,K realizing the ratios (take K≡2 at all five primes, C≡2c, take C≡K≡1 mod 3, then increase K without changing its residues until C<3K). For each branch take a distinct large lift satisfying t≡2 mod 3 and the five displayed or neutral residues, with C+Kt>2(C+5K). Finally scale both parameters by the product of all primes through 177 except the five witness primes and 3. There are at most 17+20·8=177 addresses, so no additional wheel fills. At witness primes every transversal passes and each assigned pair fails, proving the exact complex. Modulo 3 the alternating prefix visits only 0 and 2C and every full mark is zero. This concerns synthetic admissibility, not consecutive-prime occurrence.

## Replay (JavaScript)

```js


function commonBank(p,C,only){
 const A=(x)=>((x%p)+p)%p,all=(1n<<BigInt(p))-1n;
 let x=0,S=1n;
 for(let i=0;i<16;i++){x=A(x+C+(i<8?(i&1?0:1):5));S|=1n<<BigInt(x);}
 let M=all^S;if(!M)return [];
 const Q=new Map();
 for(let mask=only?1:0;mask<2;mask++)for(let t=0;t<p;t++){
  let xx=x,V=S;
  for(let i=0;i<8;i++){xx=A(xx+C+(mask||!(i&1)?t:0));V|=1n<<BigInt(xx);}
  let B=all^V;if(B&&!Q.has(B))Q.set(B,[mask,t,B]);
 }
 return [x,M,[...Q.values()]];
}

function caps(only,checkTransversal) {
 return [5,7,11,13,17,19,23,29,31].map(p=>{
  let best=0;
  for(let c=0;c<p;c++){
   const bank=commonBank(p,c,only),Q=bank[2]??[],M=bank[1],E=[];
   for(let i=0;i<Q.length;i++)for(let j=i+1;j<Q.length;j++)
     if(!(Q[i][2]&Q[j][2]))E.push([i,j]);
   const compatible=(e,f)=>e.every(i=>f.every(j=>Boolean(Q[i][2]&Q[j][2])));
   function go(k,R,T){
     best=Math.max(best,k);
     for(let i=0;i<R.length&&k+R.length-i>best;i++){
       const U=checkTransversal?T.flatMap(t=>R[i].map(j=>t&Q[j][2])):T;
       if(checkTransversal&&U.some(t=>t===0n))continue;
       go(k+1,R.slice(i+1).filter(e=>compatible(R[i],e)),[...new Set(U)]);
     }
   }
   go(0,E,[M]);
  }
  return best;
 });
}
const target="0,0,1,2,3,2,2,0,0";
if(caps(false,true).join()!==target||caps(true,true).join()!==target||
   caps(false,false).join()!=="0,0,1,3,7,4,2,0,0")throw Error("census");
```
