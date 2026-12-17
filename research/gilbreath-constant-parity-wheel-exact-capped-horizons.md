# Exact capped horizons for constant-parity prime-gap tails

The [uncapped wheel-span result](https://github.com/eliottcassidy2000/math/blob/0a3e9e7eec8a1b904c4251fed874588008826d4e/research/gilbreath-parity-tail-exact-wheel-span-and-odd-run-recursion.md) prices the minimum total size of a constant-parity tail, such as those obtained by [inverting the Pascal plateau](https://github.com/eliottcassidy2000/math/blob/9f0f4d87edd39b9630d27fbea21f72181a112d46/research/gilbreath-pascal-plateau-inverse-prime-gap-primorial-fence.md). The bottleneck objective is different: with a cap K on every half-gap, how long can a constant-parity path be on an odd wheel W? The answer uses an opposite greedy rule on the odd branch.

Look at the increasing sequence of surviving sites x with gcd(x,W)=1. As in the uncapped proof, an integer translation identifies prime half-gap distances with distances on this wheel, provided the primes exceed all prime factors of W.

## Exact deterministic rules

**Even half-gaps.** Restrict to the initial parity sublist. Every skipped surviving site of that parity could be inserted without exceeding the cap, and all new increments are even. Therefore the horizon is the longest chain of consecutive sites in that sublist with every gap at most K, or infinity if no barrier occurs in a period. It suffices to advance to the earliest surviving site of the same parity, stopping if it is too far.

**Odd half-gaps.** Cut the full survivor list into maximal same-parity runs. An odd jump that skips runs can be refined into one visit to each skipped run, with every new jump still odd and at most K: the run parities alternate, and all newly inserted sites lie strictly between the original endpoints. It therefore suffices to advance one run at a time when maximizing horizon. Within the current run, a later position dominates an earlier one for this purpose. The entirety of the next run is later than either, and the right reach x+K grows with x. Thus from x choose the **last** reachable site in the immediately next run, stopping if none is reachable. For a fixed starting run one may start at its last site. This rule is not the earliest-site rule that minimizes the total span, and it does not minimize total span among paths of a prescribed length under a cap.

Both rules commute with translation by W (under this translation colors may reverse, but parity differences do not). They induce partial functional graphs on the surviving residues. A directed cycle certifies infinite horizon; otherwise the exact maximum counts the edges on a longest path before a dead end. For a finite horizon, the same value is a necessary bound for any actual consecutive-prime tail, regardless of starting residue.

## Exact thresholds and near-threshold horizons

For each parity the first number below is the lowest half-gap cap that permits arbitrarily long paths; in parentheses is the maximum number of steps at the previous parity-compatible cap (two less).

| Odd wheel W | Even cap (previous horizon) | Odd cap (previous horizon) |
|---:|---:|---:|
| 3 | 4 (1) | 3 (1) |
| 15 | 6 (5) | 5 (7) |
| 105 | 10 (45) | 7 (29) |
| 1155 | 14 (427) | 9 (124) |
| 15015 | 22 (3625) | 13 (1367) |
| 255255 | 26 (78397) | 15 (13758) |

For a 64-step tail, the wheel through 13 already forces at least one half-gap of size **10 if even**, or **7 if odd**: the preceding caps 8 and 5 stop at 41 and 29 steps, respectively, while caps 10 and 7 allow 106 and 118. Through 17 the 64-step cutoffs remain 10 and 7; under those caps its horizons are 93 and 87. For odd half-gaps on W=15015, every individual run boundary can be crossed with cap 11 (the largest ordinary survivor gap is 11), yet no infinite path exists at cap 11. The obstruction comes from joining choices across runs, not any single boundary in isolation. The table does not assert prime realizations.

## Replay

```js
function wheelCap(W,K,odd) {
  const gcd=(a,b)=>b?gcd(b,a%b):a;
  const p=Array.from({length:W},(_,i)=>i).filter(i=>gcd(i,W)===1);
  const m=p.length, ext=[...p,...p.map(x=>x+W),...p.map(x=>x+2*W)];
  const f=p.map((x,i)=>{
    let j=i+1;
    if (!odd) {while((ext[j]-x)%2)j++;return ext[j]-x<=K ? j%m : -1;}
    while(!((ext[j]-x)%2))j++;
    if(ext[j]-x>K)return -1;
    while((ext[j+1]-x)%2 && ext[j+1]-x<=K)j++;
    return j%m;
  });
  const lengths=Array(m).fill(-1);
  let best=0;
  for(let i=0;i<m;i++){
    const path=[], seen=new Set();
    let k=i;
    while(k!==-1 && lengths[k]<0 && !seen.has(k)){seen.add(k);path.push(k);k=f[k];}
    if(k!==-1 && lengths[k]<0)return Infinity;
    let d=k===-1?-1:lengths[k];
    while(path.length)lengths[path.pop()]=++d;
    best=Math.max(best,lengths[i]);
  }
  return best;
}
for(const W of [3,15,105,1155,15015,255255])
  for(const odd of [0,1])
    for(let K=odd||2;;K+=2){
      const h=wheelCap(W,K,odd);
      if(h===Infinity){console.log(W,odd,K,wheelCap(W,K-2,odd));break;}
    }
```

An independent replay built the full graph of all parity-compatible increments up to K, checked acyclicity by topological sorting, and computed the longest path when acyclic. It agreed in all 240 cases with W through 15015, both parities and 1≤K≤24. This result adds unsigned bottleneck constraints to a parity model, but does not prove the Gilbreath leading wall.
