# Four more exact full-wheel rainbow guard spans

Extending the [20–28 guard spans](https://github.com/eliottcassidy2000/math/blob/2446a689a1ab44580d2441210447b63106d7d687/research/heraclitus-gilbreath-full-wheel-rainbow-cycle-spans-20-28.md), the exact full-wheel minima are:

| Cycle length | Minimal span in odd-slot coordinates |
|---:|---:|
| 30 | 683 |
| 32 | 827 |
| 34 | 857 |
| 38 | 1013 |

In each case the first viable balanced prime palette actually embeds and misses at least one residue class at every odd prime. This gap between necessary palette balance and sufficient embedded positions is genuine: see the [hostile six-edge palette](https://github.com/eliottcassidy2000/math/blob/dd295fedad1c0522634e613df8ff7099458eca16/research/gilbreath-two-hit-balanced-palette-geometric-slack.md). Thus the witness check below is indispensable.

## Lower bound and independently checked placements

All edge lengths exceed half the span, so the signed edges alternate between the two midpoint shores. Modulo 3 the wheel leaves only two residues and an edge cannot stay in one of them. Parity is likewise fixed on each shore. Consequently all labels lie in a single mod-six class, and the two alternating halves of a cycle are disjoint equal-cardinality sets with the same sum. Test the largest label H itself as the candidate span: if a palette fits any larger span then its labels remain above H/2, so checking successive prime H loses no candidates. For each union, a cardinality-indexed integer bitset checks its split into equal halves. The displayed witnesses separately verify cyclic geometry and all odd primes at most the vertex count; a larger prime cannot be filled.

At lengths 36, 40 and 42 the palette method gives lower bounds 953, 1061 and 1103 respectively; no embedding at those bounds is asserted here.

```js
const prime=n=>n>1&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d);const P=Array.from({length:1800},(_,i)=>i+1).filter(prime);
function find(n,prev){
 let k=n/2;
 for(const H of P){if(H<prev)continue;
 for(let r of [1,5]){
  const pool=P.filter(q=>2*q>H&&q<=H&&q%6===r);if(pool.length<n)continue;
  let res=null;
  function go(i,a){if(a.length===n){let S=a.reduce((x,y)=>x+y);if(S%12!==n*r%12)return false;
    const dp=Array(k+1).fill(0n);dp[0]=1n;
    for(const v of a)for(let t=k;t>0;t--)dp[t]|=dp[t-1]<<BigInt(v);
    if(((dp[k]>>BigInt(S/2))&1n)===0n)return false;
    res=a.slice();return true;
  }
  for(;i<=pool.length-(n-a.length);i++){a.push(pool[i]);if(go(i+1,a))return true;a.pop()}return false;}
  if(go(0,[]))return [n,H,r,pool,res];
 }
 }
}

const W=[[30,683,[0,683,42,551,132,485,126,593,162,653,252,635,78,467,6,623,102,665,12,671,72,575,96,545,198,641,48,617,30,677]],[32,827,[0,827,18,737,306,725,138,701,210,677,228,671,30,587,126,743,90,767,246,755,186,785,12,695,48,551,72,665,6,803,60,761]],[34,857,[0,857,204,821,174,761,330,779,210,671,150,659,156,749,282,839,42,785,12,731,240,719,120,797,114,755,54,815,252,695,36,845,6,827]],[38,1013,[0,1013,126,887,228,911,258,851,78,905,96,737,90,953,336,845,168,1007,60,1001,30,827,6,863,306,875,312,833,246,947,36,965,12,995,18,761,162,881]]];
for(const [n,H,w] of W){
 if(find(n,0)[1]!==H||w.length!==n||new Set(w).size!==n||
    Math.min(...w)!==0||Math.max(...w)!==H)throw Error("span");
 const D=w.map((x,i)=>Math.abs(x-w[(i+1)%n]));
 if(new Set(D).size!==n||D.some(q=>2*q<=H||!P.includes(q)))throw Error("length");
 if(P.some(p=>p>2&&p<=n&&new Set(w.map(x=>x%p)).size===p))throw Error("wheel");
 console.log(n,H);
}
```

As in the earlier calculation, this is full modular guard geometry, not an example on actual consecutive primes or inside an actual fold tape.
