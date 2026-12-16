# Two-motif Pascal wheels: unavoidable filling versus a safe periodic word

**PROVED / FINITE-EXACT.** Use the two [width-eight completions and pooled wheel](https://github.com/eliottcassidy2000/math/blob/76c8a96417c9cb2624363345282d82c87cb281f0/research/gilbreath-branching-motif-prime-wheel-horizon-eventually-affine.md): in divided-by-10 units the two words A and F begin with (5,1)^4 and 21^8; A then uses (77,1)^4, while F uses 105^8. Their advances are 504 and 1032, each with 24 gaps. Within each motif the two local hits are retained. There is **no** first-hit requirement at the seam between motifs. A word is safe at p when *some* starting residue avoids zero throughout that word. This differs from one origin required to work for *every* word.

**At all but finitely many primes, some periodic mixed word is safe forever on that single wheel**, even though the union of all words fills and, for large p, each constant word also fills eventually. The finite list below is exact; it uses the divided tapes, so 2 and 5 collapse and are automatically safe for the original undivided physical tapes.

| p | Longest safe word (motifs) |
|---:|---:|
| 2 | 0 |
| 5 | 0 |
| 11 | 1 |
| 13 | 2 |
| 17 | 3 |
| 19 | 2 |
| 23 | 2 |
| 29 | 5 |
| 31 | 4 |
| 37 | 3 |
| 41 | 7 |
| 47 | 7 |
| 59 | 19 |
| 61 | 12 |
| 67 | 22 |
| 73 | 22 |
| 89 | 18 |

All other primes admit a safe periodic word. In particular pooled filling at 59 and 61 occurs in three motifs, but *every* word fills only at twenty and thirteen motifs, respectively. Longest witnesses at those two primes are FFFAAAAAAAAFAAFFAFA and FFAAFAAFFAFA. No simultaneous all-prime periodic word is claimed.

## Exact shortest safe period for sufficiently large wheels

Let p>=1170 be coprime to 24, and let a be the least representative of -2p mod 43. Set b=(p-21a)/43. Then a,b are nonnegative integers and a word with those counts has total advance 24p. The length is
```
L = a+b = (p+22a)/43.
```
In any order the word visits at most 24L+1 residues, strictly less than p since a<=42. Hence any ordering has a safe origin, and repeats forever at that origin. Conversely any periodic word safe forever must have total advance zero modulo a **prime** p, or repetitions will translate its own start through all residues. Thus its normalized advance is kp with k>=1. For k>=2 its length is at least 2p/43, larger than L. For k=1, all admissible counts of A are a+43j; the least nonnegative count minimizes length. This proves the formula for the **shortest** safe periodic word at every prime p>=1170. For composites the advance-zero converse is not asserted.

The sufficient part is a general packing criterion: for finitely many positive motif advances, divide by their gcd. If the maximum normalized advance exceeds the maximum number of new offsets per motif, every sufficiently large prime coprime to that gcd has a safe periodic word. Represent p using the largest advance plus a bounded residue correction (the other advances generate all residues modulo the largest); the total number of visits is then strictly less than p. No union over words enters the packing argument.

## Exact finite wheels

Fix the avoided residue 0; any other choice is a translation. Use the directed graph on p starting residues, with a labeled edge x -> x+D_T if the entire translated prefix set x+S_T avoids zero. A safe word acts as a path, and a directed cycle gives a periodic safe word. If there is no cycle, the longest path gives the last admissible length. This is an explicit quantifier change from the [single-motif circular-gap clock](https://github.com/eliottcassidy2000/math/blob/9ebe8b01b5a7ab29ae419898184ef82b992f2768/research/ramanujan-gilbreath-repeated-mixed-pascal-wheel-clock.md): its edges track accessible residue addresses, whereas these edges track which start still retains a common avoided address for that word.

The Node.js replay verifies every prime below the proved large-wheel threshold and the two longest examples.

```js
const tape=(t,a)=>Array.from({length:24},(_,i)=>i<8?(i%2?1:5):i<16?21:t==="A"&&i%2?1:1+4*a);
const off=g=>g.reduce((a,v)=>a.concat(a.at(-1)+v),[0]);
const A=off(tape("A",19)), F=off(tape("F",26)), D=[504,1032];
const pr=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
function avoid(p) {
 const m=x=>((x%p)+p)%p, B=[A,F].map(S=>new Set(S.map(u=>m(-u))));
 const seen=new Uint8Array(p), depth=new Int32Array(p);
 function dfs(x){
  if(seen[x]===1)return Infinity;if(seen[x]===2)return depth[x];seen[x]=1;
  let n=0;for(let t=0;t<2;t++)if(!B[t].has(x)){n=Math.max(n,1+dfs(m(x+D[t])));if(n===Infinity)return n;}
  seen[x]=2;return depth[x]=n;
 }
 let n=0;for(let x=0;x<p;x++){n=Math.max(n,dfs(x));if(n===Infinity)return n;}
 return n;
}

const finite=[];
for(let p=2;p<1170;p++)if(pr(p)){
 const d=avoid(p);if(Number.isFinite(d))finite.push([p,d]);
}
if(JSON.stringify(finite)!==JSON.stringify([[2,0],[5,0],[11,1],[13,2],[17,3],[19,2],[23,2],[29,5],[31,4],[37,3],[41,7],[47,7],[59,19],[61,12],[67,22],[73,22],[89,18]]))throw Error("finite wheel list");
for(const [p,w] of [[59,"FFFAAAAAAAAFAAFFAFA"],[61,"FFAAFAAFFAFA"]]){
 let x=0,R=new Set([0]);
 for(const c of w){const j=+(c==="F");
  for(const z of (j?F:A))R.add((x+z)%p);
  x=(x+D[j])%p;
 }
 if(R.size>=p||w.length!==avoid(p))throw Error("witness");
}
```
