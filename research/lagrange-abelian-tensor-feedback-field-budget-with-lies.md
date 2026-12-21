# Sharp noisy coefficient-field budget for abelian addition tensors

Start with [Euclid's noiseless field-panel criterion](https://github.com/eliottcassidy2000/math/blob/056c524d31aae7efc831fd2c5068cf5c2ab98a6e/research/euclid-abelian-tensor-universal-good-field-bank.md) and the [adaptive signed-register concept](https://github.com/eliottcassidy2000/abstract-structures/blob/8b0bf2f75448cd44b9f4b5594af4bcf3b865cafc/concepts/marked-path-jet-comparison/nine-point-tournament-adaptive-error-erasure-budget.md). Fix N. A query chooses a finite field of characteristic prime to N and asks for the exact local equivalence class of the full abelian addition tensor. At most t whole reports are false and at most s other reports are announced erasures. Only field queries are charged, not field size or internal computations. All queried fields can be distinct prime fields.

| N | Fixed budget | Adaptive budget |
| --- | ---: | ---: |
| Squarefree | 0 | 0 |
| Nonsquarefree, 16 does not divide N | 2t+s+1 | 2t+s+1 |
| 16 divides N | 4t+2s+2 | 3t+s+2 |

A fixed bank specifies its query list in advance. Erasures may occur anywhere.

## Two query directions and an L of three laws

By the field-panel criterion, if 16 divides N a prime size q≡3 mod 8 gives all relevant dyadic rows except row 2 (type A), and q≡5 mod 8 gives all except row 1 (type B). All other fields see subsets of at least one of these two row sets. By CRT and Dirichlet there are infinitely many distinct primes of each type meeting all odd-primary requirements simultaneously. Pairing the two successful reports then determines the law.

For the converse restrict the dyadic exponent partitions to X=(2,2), Y=(2,1,1), Z=(3,1), appending a−4 ones to each when a=v₂(N)>4, and hold each odd primary part fixed. X differs from Y only at row 1 and from Z only at row 2. Each field therefore separates X from at most one neighbor. For fixed banks both pair distances must be at least 2t+s+1, and the differing query slots are disjoint. Taking that many queries of each good type attains the lower bound.

## Adaptive upper and lower bounds

First ask distinct good type-A fields until one answer appears t+1 times. It must be correct. If r nonerased reports have been read, at least r−t−1 are already known false, leaving at most 2t+1−r lies. Take 2(2t+1−r)+1 nonerased type-B reports and use a majority. The nonerased total is 4t+3−r≤3t+2. Erasures can add only s queries in total.

For the converse, erase the first s requests. Then initially answer as X. Any correct strategy on this transcript must read at least t+1 fields distinguishing X from Y and at least t+1 distinguishing X from Z. Stop the initial honest phase the first time either count reaches t+1; the other count is b≤t. Keep X and the neighbor corresponding to the still-small count. Their report values are equal outside the latter direction. On that direction, the b previous answers and the next t−b can all be X answers; the following t can be neighbor answers. Consequently neither law is excluded at any transcript with at most 2t total queries in that direction. One needs at least (t+1)+(2t+1) nonerased requests. This uses an L, not four independently realizable row combinations.

If only one field type is needed, choose a universal prime each time and take a majority among 2t+1 nonerased reports. The same two-world balanced-transcript adversary gives the lower bound for any two distinct laws; no query can distinguish them more than once.

This reads coefficient-field equivalence classes for benign finite-group classification. It is not a tensor wire-capacity estimate or a statement about elliptic ranks.

## Small-case independent replay

The following recurrence checks the adaptive result for exponents 4–7 and t=0,…,3; an adversarially arbitrary report outside the possible classes is no worse than some report in the alphabet since it adds one discrepancy to every hypothesis.

```js
function go(n,e,s=0){
const parts=(n,b=n)=>n===0?[[]]:Array.from({length:Math.min(n,b)},(_,i)=>i+1).flatMap(k=>parts(n-k,k).map(q=>[k,...q]));
const P=parts(n),A=[...Array(2)].map((_,h)=>P.map(p=>Array.from({length:n},(_,i)=>i+1).filter(j=>j!==2-h).map(j=>p.reduce((s,k)=>s+Math.min(j,k),0)).join(","))),S=A.map(a=>[...new Set(a)]),B=A.map((a,i)=>S[i].map(x=>a.map(y=>x===y?0:1)));
const M=new Map();
function F(v,d,s){
if(v.filter(x=>x<=e).length<=1)return true;if(d===0)return false;
const key=v.join()+":"+d+":"+s;if(M.has(key))return M.get(key);
for(let i=0;i<2;i++)if(B[i].every(w=>F(v.map((x,j)=>Math.min(e+1,x+w[j])),d-1,s))&&(!s||F(v,d-1,s-1))){M.set(key,true);return true}
M.set(key,false);return false;
}
let d=0;while(!F(P.map(()=>0),d,s))d++;return {n,e,s,d,width:S.map(x=>x.length),cases:P.length,M:M.size,P,A}
}
for(let n=4;n<=7;n++)for(let t=0;t<=3;t++)for(let s=0;s<=1;s++)
 if(go(n,t,s).d!==3*t+s+2)throw Error("budget");
```
