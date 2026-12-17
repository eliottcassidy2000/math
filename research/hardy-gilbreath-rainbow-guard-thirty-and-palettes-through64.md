# A sharp 30-edge full-wheel guard at span 683

The [full-wheel rainbow guard census through 28](https://github.com/eliottcassidy2000/math/blob/2446a689a1ab44580d2441210447b63106d7d687/research/heraclitus-gilbreath-full-wheel-rainbow-cycle-spans-20-28.md) extends to **30 edges at sharp span 683** in odd-slot coordinates. The new witness reorders part of the 28-cycle and inserts the two unused guard primes 659 and 683; it does not follow just from a balanced palette. Here and below admissibility is for the selected guard sites, not occurrence as consecutive primes or inside a Gilbreath tape.

An explicit cycle, with closure back to its first entry, is
```
671, 102, 455, 96, 527, 180, 683, 0, 677, 18, 635, 48, 557, 138, 617, 60, 503, 42, 641, 78, 461, 12, 665, 72, 473, 6, 653, 162, 551, 30
```
All thirty lengths are distinct primes in (683/2,683], and the two alternating sums are both 7725. The smaller primes 3,5,7,11,13,17,19,23,29 miss at least the residues 1,4,3,2,10,15,13,8,7 respectively. Larger primes cannot be filled by thirty vertices. The witness retains a contiguous segment of the previous 28-cycle, with the remainder rerouted to insert the new lengths.

For the lower bound, lengths above half the span join opposite shores. Each shore has one residue mod 3 because the vertex set misses a mod-3 class and all the labels are nonzero mod 3; its parity is also fixed because every label is odd. Thus every guard length has the same residue mod 6. If H is the largest length used, every length still lies in (H/2,H] even if the embedding has a larger span. Among prime H<683, neither single residue class contains 30 primes in that interval (maximum 29, by the finite replay). Hence no smaller span works.

## Exact balanced-palette lower thresholds for longer cycles

These are the first windows admitting an equal-sum equal-cardinality split of distinct lengths in one mod-six class. **Only the 30 row has an embedding claimed here.** In particular the 64 row switches to residue one; it is not another realization of a 64-tiling tournament bank.

| Length | First palette span | Residue mod 6 | Available primes in that class |
|---:|---:|---:|---:|
| 30 | 683 | 5 | 30 |
| 32 | 827 | 5 | 33 |
| 34 | 857 | 5 | 34 |
| 36 | 953 | 5 | 37 |
| 38 | 1013 | 5 | 38 |
| 40 | 1061 | 5 | 40 |
| 42 | 1103 | 5 | 43 |
| 44 | 1109 | 5 | 44 |
| 46 | 1259 | 5 | 46 |
| 48 | 1301 | 5 | 48 |
| 50 | 1427 | 5 | 50 |
| 52 | 1481 | 5 | 53 |
| 54 | 1499 | 5 | 55 |
| 56 | 1523 | 5 | 56 |
| 58 | 1571 | 5 | 58 |
| 60 | 1607 | 5 | 60 |
| 62 | 1709 | 5 | 62 |
| 64 | 1801 | 1 | 64 |

The replay enumerates each candidate prime endpoint H, each class, and every choice of n labels, then performs a cardinality-marked subset-sum using normalized labels (q−r)/6. If the original total is not 2kr mod 12, where n=2k, no split works. This is an exact shorter-span exclusion for each row. The need for a separate embedding is real, as in the [geometric-slack example](https://github.com/eliottcassidy2000/math/blob/dd295fedad1c0522634e613df8ff7099458eca16/research/gilbreath-two-hit-balanced-palette-geometric-slack.md).

```js
const isP=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true};
const P=Array.from({length:3000},(_,i)=>i).filter(isP);
const res=[];
function split(T,k,r){let found=null;
 function dive(i,U,S){if(found)return;if(U.length===2*k){if(S%12!==2*k*r%12)return;
 let dp=Array(k+1).fill(0n);dp[0]=1n;let js=U.map(q=>BigInt((q-r)/6)),target=(S/2-k*r)/6;
 for(let j=0;j<js.length;j++)for(let c=Math.min(k,j+1);c>=1;c--)dp[c]|=dp[c-1]<<js[j];
 if(((dp[k]>>BigInt(target))&1n)===0n)return;
 let A=[],B=[];
 // Recover a bitset witness using suffix tables.
 const D=Array.from({length:U.length+1},()=>Array(k+1).fill(0n));D[U.length][0]=1n;
 for(let j=U.length-1;j>=0;j--){D[j][0]=1n;for(let a=1;a<=k;a++)D[j][a]=D[j+1][a]|(D[j+1][a-1]<<js[j]);}
 let c=k,t=target;for(let j=0;j<U.length;j++){if(c>0&&((D[j+1][c-1]>>BigInt(t-Number(js[j])))&1n)){A.push(U[j]);c--;t-=Number(js[j]);}else B.push(U[j]);}
 if(c||t)throw Error("split");
 found=[A,B];return;}
 for(let j=i;j<=T.length-2*k+U.length;j++)dive(j+1,[...U,T[j]],S+T[j]);
 }
 dive(0,[],0);return found;
}
for(let n=30;n<=64;n+=2){let picked=null;
 for(const H of P){for(const r of [1,5]){const T=P.filter(x=>2*x>H&&x<=H&&x%6===r);if(T.length<n)continue;const s=split(T,n/2,r);if(s){picked={n,H,r,T,s};break;}}
 if(picked)break;}
 if(!picked)throw Error(n);res.push(picked);console.log(JSON.stringify(picked));}

const w=[671,102,455,96,527,180,683,0,677,18,635,48,557,138,617,60,503,42,641,78,461,12,665,72,473,6,653,162,551,30], H=683;
const E=w.map((x,i)=>Math.abs(x-w[(i+1)%w.length]));
if(w.length!==30||new Set(w).size!==30||Math.min(...w)!==0||Math.max(...w)!==H||
   new Set(E).size!==30 || E.some(q=>!isP(q)||2*q<=H)||
   P.some(p=>p>=3&&p<=30&&new Set(w.map(x=>x%p)).size===p))throw Error("witness");
for(const h of P.filter(p=>p<H))for(const r of [1,5])
 if(P.filter(q=>q<=h&&2*q>h&&q%6===r).length>=30)throw Error("lower bound");
```
