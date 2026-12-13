# Fewer deleted primes can still break a genuinely merged shelf

The [anchored subsequence obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/2f2da3974109449eb024d38551b942d04a7e492a/abstract-concepts/gilbreath-prime-subsequence-merge-without-binary-apex.md) starts at prime 3, allows omitted primes, and exhibits a final shelf that genuinely merges at tick one but subsequently escapes the binary range. The [exact cooling deadline](https://github.com/eliottcassidy2000/math/commit/9455c4b1dd5cf3088827af9ae12b6cfc5c8f59fc) distinguishes removing the jump from paying for it later. Here is a separate finite axis: the omission budget, the first bad prefix, and whether its final shelf is already a singleton.

## A four-omission example with a proper final merge

Take every prime from 3 to 79 except **19, 47, 53, 71**:
```
3,5,7,11,13,17,23,29,31,37,41,43,59,61,67,73,79.
```
Every terminal shelf from the half-gap's parity to its original height collapses by its own apex. All proper prefix apices are binary. The last half-gap is 3, with candidate shelf {1,3}. For the final prefix the driver word (the prior right edge) is
```
3,0,2,3,2,1,0,4,0,0,1,0,1,0,0.
```
The shelves at ticks 0 through 5 are respectively {1,3}, {0,2}, {0,2}, {0,2}, {1,3}, {1}. The subsequent actual heights are
```
0,0,4,4,4,3,3,2,2,2.
```
So the final genuine merge costs five ticks, the first hot jump is at tick eight, and the two later cooling ones do not pay down the height four. The endpoint is 2.

Reinserting 47, 53 or 71 separately makes the final apex binary. Reinserting 19 does not; it restores a height-four failure and a *nonmerging shelf* at the earlier prefix ending at 59. Conversely, deleting 19 from that three-omission intermediate tape repairs the preceding prefixes but does **not** repair the final apex. Restoring primes need not act monotonically on intermediate compatibility, even when all labels remain prime. All sixteen subpatterns of the four deletions can be checked with the same append rule; the unedited list through 79 has final apex zero and all shelves merge.

## Exact finite frontier

Fix the prime-3 anchor and count all skipped primes between it and the final label. Require a merged terminal shelf at every prefix and all **proper** prefix apices binary. A witness is a first nonbinary apex. Call it *proper-merge* if its final initial shelf contains more than one value (so its merge tick is positive). The exact bounded checks are:

| Omission budget (at most) | Witness type | Result |
|---:|---|---|
| 1 | either | none through endpoint 3,677 |
| 2 | either | earliest endpoint 73, omit 59 and 67, final shelf already singleton |
| 3 | either | earliest endpoint 31, omit 13, 17 and 23, final shelf already singleton |
| 3 | proper-merge | none through endpoint 251 |
| 4 | proper-merge | earliest endpoint 79, the unique qualifying deletion set there |
| 5 | proper-merge at tick one | earliest endpoint 53, the five-omission published example |

For example, the three-omission case is (3,5,7,11,19,29,31) with half-gaps (1,1,2,4,5,1). Classes with final singleton do not answer the stronger gluing question; the four-omission statement does. These are finite exclusions, not assertions that one or three omissions can never work beyond the stated search limits. None is a counterexample for consecutive primes.

## Certificate and replay

For a retained next prime, append its actual half-gap g to the previous right-edge tape d. The new tape starts at g and iterates x↦|x−d_j|; at the same time propagate the endpoints of [g mod 2,g]_2. This gives both the actual apex and the first integral merge, without enumerating the shelf. The search enumerates possible next retained primes with the remaining omission budget. Pruning a prefix with an unmerged shelf or a bad earlier apex is valid because both violate the required history forever, not because a later prefix could never cool.

Compare [dyadic donor repair by a deadline](https://github.com/eliottcassidy2000/math/blob/bede7609a6a0d27941fcb95edd4500da379a8fbb/01-canon/theorems/THM-3343-shifted-donor-rotation-bisects-exactly-the-dyadic-annuli.md), the [two visibly different reset continuations](https://github.com/eliottcassidy2000/math/blob/d3d49b644eb6cb05925b2ec6333353f0d50a3f4b/research/gilbreath-prime-prefix-last-height-and-8192-binary-certificate.md), and an independent port restriction in the [square-sum single-edge repair](https://github.com/eliottcassidy2000/math/blob/a919959b04ad258fad211efff33f73d7a55d882a/research/square-sum-marked-21-7-and-24-8-port-edits.md). An admissible edit, a genuine merge, and a correct terminal integer are three different tests; no local-to-global arithmetic comparison follows just from the first two.

```js
function prime(p){for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true}
const P=Array.from({length:4500},(_,i)=>i+3).filter(prime);
function append(d,g){
 let a=g&1,b=g,t=a===b?0:-1;const e=[g];
 for(let j=0;j<d.length;j++){
  const c=d[j];e.push(Math.abs(e[j]-c));
  if(t<0){const lo=c<a?a-c:c>b?c-b:(c-a)&1;
   b=Math.max(Math.abs(a-c),Math.abs(b-c));a=lo;if(a===b)t=j+1;}
 }
 return [e,t];
}

function scan(limit,K,kind,stopBad){
 let best=null,first=[],counts={tested:0,deadShelf:0,notTarget:0,priorBad:0};
 function f(j,d,word,omits,trace){
  if(best&&j>=best.i)return;
  for(let k=j+1;k<=Math.min(limit,j+1+K-omits.length,best?.i??limit);k++){
   const o=omits.concat(P.slice(j+1,k)),gap=(P[k]-P[j])/2;const [e,t]=append(d,gap);counts.tested++;
   if(t<0){counts.deadShelf++;if(kind!=="raw")continue;}
   const h=e.at(-1),w=word.concat(P[k]),tt=trace.concat([[gap,t,h]]);
   if(h>=2){
    if(kind==="raw"||kind==="any"||kind==="merge"&&t>0||kind==="early"&&t===1){
     const q={i:k,p:P[k],o,w,tt};if(!best||k<best.i){best=q;first=[q]}else if(k===best.i)first.push(q);continue;
    }
    ++counts.notTarget;
    if(stopBad){++counts.priorBad;continue;}
   }
   f(k,e,w,o,tt);
  }
 }
 f(0,[],[3],[],[]);return {best,first,counts};
}

for(const [n,k,mode,expect] of [[512,1,"any",null],[25,2,"any",73],[25,3,"any",31],[52,3,"merge",null],[24,4,"merge",79],[30,5,"early",53]]){
 const s=scan(n,k,mode,true);
 if((s.best?.p??null)!==expect||(expect&&s.first.length!==1))throw Error([n,k,mode,s]);
 console.log({through:P[n],k,mode,expected:expect,counts:s.counts,example:s.best});
}
```
