# Exact three-local fault budgets on composite and one-flag-short shores

Extend [Hadamard’s transversal triple construction](https://github.com/eliottcassidy2000/math/blob/b08db1ca4e0914a4051365cc69871dad98558b9b/research/gilbreath-systematic-three-local-many-faults-transversal-triples.md). For every q≥1, every 1≤k≤q, and either m=3q or m=3q−1, the exact number of fixed systematic XOR reads of fan-in at most three and distance k+1 is

    m + ceil(mk/3).

The same result applies to a binary classification problem when every nonzero input difference crosses between classes somewhere; no arithmetic endpoint is inferred. The lower bound follows by changing a single flag: every flag must be touched by k extra checks. The point here is to meet that bound for arbitrary composite shores and after deleting a flag.

## A cyclic construction at every q and k, with no repeated pairs

Write three shores A,B,C over Z/q. A parallel class with shifts (t,s) consists of {A_i,B_(i+t),C_(i+s)} over all i. Such classes share no pairs as long as t, s and s−t are each distinct across classes.

For odd q use s=2t mod q, simultaneously for all t=0,…,q−1. For even q and k≤q−1, take t=0,…,k−1 and s=2t mod (q−1) as its least nonnegative representative, then use (t,s) in the size-q clock. For the full prefix 0≤t≤q−2, the integer differences s−t run once through the interval [−(q/2−1),q/2−1], so no two are equal mod q. The other two lists are injective as well. At k=q simply take the q² Latin square triples {A_i,B_j,C_(i+j)}; they use every cross-shore pair exactly once. The last case need not use the same parallel-class presentation as its predecessor.

## Delete one flag and regroup only its lost checks

Delete A_0. It belonged to k triples and their surviving B and C endpoints are each distinct within their own shore. Leave all other checks untouched. If k≡0 mod 3, regroup each shore's endpoints into triples. If k≡2 mod 3, additionally use one two-flag remainder per shore. If k≡1 mod 3, reserve one original crossed pair as a two-flag check and regroup the rest within their shores. The crossed pair now appears nowhere else, and internal pairs cannot repeat because the untouched checks were transversal and the new groups within each shore are disjoint. Every surviving flag again has degree k. The replacement uses exactly ceil(2k/3) checks instead of k, yielding ceil((3q−1)k/3) extra checks, the lower bound.

For any s changed flags, the raw k s incidences lose at most s(s−1) when taking XOR parity: a check meeting the support in j flags loses j−(j mod 2)≤2 binom(j,2), and no pair repeats. For 1≤s≤k this gives total distance at least s(k+2−s)≥k+1 after direct reads. For s≥k+1 direct reads alone suffice. Singletons attain the bound.

At the 24-candidate menu, distance nine uses 88 systematic three-local reads; delete any one candidate and distance nine needs only 85. At 30 candidates (composite shore size ten), distance 11 needs 130 reads; at 29 it needs 126. The proof applies to arbitrary flag names and protects reading the fixed certificate, not deriving the tolls.

## Recursive range and archives

At m=3^a q, use the same transversal construction across thirds, then recurse inside each third. No pair belongs to more than one level. Choosing the levels' degrees independently gives every k≤(m−q)/2, so on a pure power-of-three board the construction reaches all k≤(m−1)/2. This explains the affine-plane case as the first genuinely two-level example, without using a field for composite shores.

- [The 64-clock strided transfer](https://github.com/eliottcassidy2000/math/blob/3a25cbbc2a696a04b67c67f4e2fd8eae85a392d1/research/lonely-runner-strided-fixed-bank-exact-transfer.md) also separates physical lanes from a shared budget, but preserves a different observable.
- [Period-37 Frobenius orbit wires](https://github.com/eliottcassidy2000/math/blob/eb9a07777485472b2672433070e1b1de1053e1f5/research/gilbreath-period37-hidden-frame-noisy-permuted-wires.md) give a different setting where exact distance depends on physical incidence, not just rank.
- [Physical deficit graph seam](https://github.com/eliottcassidy2000/math/blob/6263f5d2c1e95c35f5657d1188fbbde613030a7b/research/gilbreath-prime2-physical-deficit-graphic-sum.md) motivates leaving the original rows untouched off the deleted seam.

## Exact replay

Checks all budgets, degrees, and pair collisions in 1,332 instances. These certify distance by the preceding incidence argument.

```js
function construct(q,k,remove){
 const rows=[];
 if(k===q){for(let i=0;i<q;i++)for(let j=0;j<q;j++)rows.push([i,q+j,2*q+(i+j)%q]);}
 else for(let t=0;t<k;t++){let s=q%2?2*t%q:2*t%(q-1);for(let i=0;i<q;i++)rows.push([i,q+(i+t)%q,2*q+(i+s)%q]);}
 if(!remove)return rows;
 const cut=rows.filter(x=>x[0]===0), rest=rows.filter(x=>x[0]!==0);
 if(k%3===1){const [,b,c]=cut.pop();rest.push([b,c]);}
 for(let side=1;side<=2;side++)for(let i=0;i<cut.length;i+=3)rest.push(cut.slice(i,i+3).map(x=>x[side]));
 return rest;
}
function verify(){
 let count=0;
 for(let q=1;q<=36;q++)for(let k=1;k<=q;k++)for(let del=0;del<=1;del++){
  const R=construct(q,k,del),m=3*q-del,D=new Int32Array(3*q),E=new Set;
  if(R.length!==Math.ceil(m*k/3))throw [q,k,del,"budget"];
  for(const a of R){for(const i of a)D[i]++;
   for(let i=0;i<a.length;i++)for(let j=0;j<i;j++){let id=Math.min(a[i],a[j])*3*q+Math.max(a[i],a[j]);if(E.has(id))throw [q,k,del,"pair"];E.add(id);}}
  if(Array.from(D).some((v,i)=>v!==(del&&i===0?0:k)))throw [q,k,del,"degree"];
  count++;
 }
 return count;
}
console.log(verify());
```
