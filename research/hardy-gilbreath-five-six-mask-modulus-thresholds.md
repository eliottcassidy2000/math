# Five and six mask bits: exact modular thresholds, with a composite winner

Extend the [four-bit threshold model](https://github.com/eliottcassidy2000/abstract-structures/blob/25beee2bd7192c4f4ef7923f9ebe991102349871/research/gilbreath-four-mask-modulus-first-three-four-read-threshold.md) by taking d bits, addresses 0<=s<4d, and factors max(1,s+1-4j) at site j, with any guard mask. This is a declared extension of the finite prepared-read model, not a claim that all those masks occur on the prime wall.

| d | Least modulus for four reports | Least modulus for three reports |
|--:|--:|--:|
| 4 | 11 | 17 |
| 5 | 11 | 51 |
| 6 | 17 | 157 |
| 7 | not checked | 431 |
| 8 | not checked | 1033 |

All budgets correct one adversarial symbol error. For d=5 the four-report address/guard bank modulo 11 is (13,31),(17,21),(17,30),(19,31). For d=6 modulo 17 use (13,59),(21,63),(23,54),(23,63). Each two-coordinate projection is injective. Below the reported moduli, each candidate row is a vertex and an edge marks an injective two-row projection. Exhaustion of the cliques excludes all smaller moduli. Below these thresholds the modulus is also smaller than the number of masks, so repeated rows cannot occur in a valid four-bank.

For three reads each row must itself be injective, so it must retain every bit, all factors must exceed one, and q>=2^d. If any bit is absent or has factor 1 it is invisible. The remaining check has only three addresses for each q, and allows zero factors and composite moduli. Repeat an injective row three times. The winning addresses for d=4,5,6,7,8 are respectively 15,19,21,25,30.

The new five-bit winner q=51 is composite for a reason. Its row is (20,16,12,8,4). Modulo 3 the output vanishes exactly if the factor 12 is selected. Modulo 17, after dividing by that factor if selected, the other four factors (20,16,8,4) have base-3 logarithms (1,8,10,12), with distinct 2-adic valuations (0,3,1,2). Their subset sums modulo 16 are therefore all distinct (take the lowest valuation in a nonempty signed difference). The mod-3 zero test carries a fifth bit without requiring a fifth binary exponent in the unit group mod 17. No nonunit was discarded in the lower-bound search.

## Exact replay
```js
function solve(d,q,want){const K=1<<d,R=new Map();for(let s=0;s<4*d;s++)for(let S=1;S<K;S++){let a=[1];for(let j=0;j<d;j++){let v=(S>>j&1)? Math.max(1,s+1-4*j)%q:1;for(let i=0;i<1<<j;i++)a.push(a[i]*v%q);}const n=new Set(a).size;if(want===3&&n===K)return [[s,S]];if(n>1&&n*q>=K)R.set(a.join(),{a,s,S,n});}if(want===3)return null;let A=[...R.values()],E=A.map(()=>new Set());for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){if(A[i].n*A[j].n<K)continue;const k=new Set();for(let t=0;t<K;t++)k.add(q*A[i].a[t]+A[j].a[t]);if(k.size===K)E[i].add(j);}for(let i=0;i<A.length;i++)for(let j of E[i])for(let k of E[j])if(E[i].has(k))for(let l of E[k])if(E[i].has(l)&&E[j].has(l))return [i,j,k,l].map(x=>[A[x].s,A[x].S]);return null}
for (const [d,r,Q] of [[4,4,11],[4,3,17],[5,4,11],[5,3,51],
    [6,4,17],[6,3,157],[7,3,431],[8,3,1033]]) {
  for(let q=r===3?1<<d:Math.ceil(Math.sqrt(1<<d));q<=Q;q++){
    const bank=solve(d,q,r);
    if(Boolean(bank)!==(q===Q))throw Error([d,r,q]);
    if(bank)console.log(d,r,q,bank);
  }
}
```
