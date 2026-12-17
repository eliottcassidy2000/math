# Four-mask coding: distinct rows are not distinct addresses

Continue the [four-mask multiplicative palette model](https://github.com/eliottcassidy2000/abstract-structures/blob/25beee2bd7192c4f4ef7923f9ebe991102349871/research/gilbreath-four-mask-modulus-first-three-four-read-threshold.md). At a common modulus q, a row (s,S) sends mask x to the product of max(1,s+1−4j) over bits j in x∩S, for 0≤s≤15 and 0≤j≤3. Distinct addresses prohibit reusing s even with another S. Distinct rows only prohibit repeating its full response function. We study fixed banks.

| Restriction | Budget | Least common modulus |
| --- | --- | --- |
| Distinct addresses | 3 reads, one wrong | 43 |
| Distinct addresses | 4 reads, one wrong | 13 |
| Distinct rows, addresses may recur | 6 reads, two wrong | 17 |
| Distinct addresses | any reads, two wrong | impossible |

## Why the last bit controls the address bound

Bit 3 can affect only addresses 13, 14 and 15: its factor is 1 everywhere below. Thus two masks differing only in bit 3 have at most three disagreements, for any modulus and any number of distinct addresses. The distance requirement for t wrong and e erased reports is 2t+e+1. In particular, two errors are impossible with unique addresses. This proof allows zero outputs. With separate physical observations at reused addresses it no longer applies.

Three reads correcting one error require every row to be injective by itself. Only the three above addresses with S=15 can possibly do it. Take their integer subset products P_s(x). Exactly the moduli dividing at least one nonzero difference P_s(x)−P_s(y) obstruct that row (if some integer products repeat, that row never works). Here all three integer rows are injective. Testing the finite range through 43 shows that 43 is the first modulus outside the union of their divisor sets. The explicit bank uses all three full rows. For four reads, every *pair* of reports must separate all masks. The graph of such pairs, restricted to edges joining different addresses, first has a K4 at modulus 13. A witness is (5,3), (13,14), (14,13), (15,15).

## Pair-projection banks with repeated addresses

Even if addresses and rows may repeat, at most seven reports can separate all masks on *every pair* of report positions. Indeed, at most one position can miss any given bit (where a missed bit means the function is independent of it). Thus at most four positions have any missing bit. Every other position must use all four factors at one of the three full-support addresses, with S=15. When q<16, none of those three full rows can be repeated: the pair of equal rows is not injective. The seven-position bound therefore holds for **distinct response functions at every q**, and for arbitrary banks at q<16. Without either restriction it need not hold: an injective function may be repeated arbitrarily often.

At 17 the seven-position bound for distinct rows is sharp. Witness:
```
(9,15), (13,11), (13,13), (13,15), (14,14), (14,15), (15,15)
```
The four incomplete rows each forget a different bit. This bank has distance 6 and corrects two errors and one erasure; delete its first row to obtain distance 5 in six reads. No six-row bank at a smaller modulus attains distance 5, by the exact pair-graph replay below. Five distinct rows could not correct two errors, since each would have to be injective and there are only three candidate functions. This identifies 17 as the first modulus attaining the optimal six-read length in the distinct-row model.

This is a separation between an arithmetic address, a row's full response, and a physical observation. It is an exact result about the abstract mask bank, not prime realizability or Gilbreath's conjecture.

## Replay (plain JavaScript)

```js
function product(s,S,x){
 let a=1;
 for(let j=0;j<4;j++) if((S&x)>>j&1) a*=Math.max(1,s+1-4*j);
 return a;
}
function rows(q){
 const R=[];
 for(let s=0;s<16;s++)for(let S=1;S<16;S++){
  const A=Array.from({length:16},(_,x)=>product(s,S,x)%q);
  if(new Set(A).size>1)R.push({s,S,A});
 }
 return R;
}
function hasClique(q,n,distinctAddress){
 const R=rows(q);
 const E=R.map((r,i)=>new Set(R.flatMap((t,j)=>
  j>i&&(!distinctAddress||r.s!==t.s)&&
  new Set(r.A.map((x,k)=>q*x+t.A[k])).size===16?[j]:[])));
 function go(L,k){
  if(!k)return true;
  for(let i=0;i<=L.length-k;i++)
   if(go(L.slice(i+1).filter(j=>E[L[i]].has(j)),k-1))return true;
  return false;
 }
 return go(R.map((_,i)=>i),n);
}
function check(q,B,d){
 const A=Array.from({length:16},(_,x)=>B.map(([s,S])=>product(s,S,x)%q));
 let D=B.length;
 for(let x=0;x<16;x++)for(let y=0;y<x;y++)
  D=Math.min(D,A[x].filter((v,i)=>v!==A[y][i]).length);
 if(D!==d)throw Error('distance '+q+': '+D);
}
for(let q=2;q<13;q++)if(hasClique(q,4,true))throw Error('four addresses '+q);
for(let q=2;q<17;q++)if(hasClique(q,6,false))throw Error('six rows '+q);
for(let q=2;q<=43;q++){
 const n=rows(q).filter(r=>new Set(r.A).size===16).length;
 if((n===3)!==(q===43))throw Error('three injective rows '+q);
}
check(13,[[5,3],[13,14],[14,13],[15,15]],3);
check(43,[[13,15],[14,15],[15,15]],3);
const B=[[9,15],[13,11],[13,13],[13,15],[14,14],[14,15],[15,15]];
check(17,B,6);
check(17,B.slice(1),5);
```
