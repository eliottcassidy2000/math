# Multiple lies in the mod-192 named-cut guard

The [one-lie analysis](https://github.com/eliottcassidy2000/math/blob/8dfd9aedf4f5763fe1b0799274857bf81f4626f3/research/gilbreath-288-mod192-one-lie-named-label-six-reads.md) reduces the 545 positions to five ordered verdict bands, good/bad/good/bad/good, with four usable separating cuts. The fixed cost with e arbitrary lies is exactly 4(2e+1) for every nonnegative integer e. The adaptive cost is exactly 3(e+1) for each e=0,…,10 (finite replay below). The formula for unrestricted e is not established here.

For the fixed lower bound, take the neighboring representatives −136, −135, −134, 104, 105. Each neighboring opposite-verdict pair differs at only one physical cut. Their transcript Hamming distance must be at least 2e+1, or the two radius-e balls intersect. Independently repeat each cut 2e+1 times for equality. This is a separate mandatory cost on each named cut, not an information-count lower bound.

For adaptation, a five-coordinate mismatch count describes the entire relevant state. Cap each count at e+1. A terminal state has feasible coordinates only of one verdict (or none). On a query, the existential choice of cut is followed by the universal choice of bit. The four named cut offsets achieve the upper bound on all placements, including those inside wide good bands. For necessity, restrict to the five displayed reps: any raw query is constant or realizes one of the four cuts on those representatives. Constant queries have an honest reply leaving the state unchanged and cannot help a bounded worst-case strategy. Off-alphabet replies can be assigned to either bit because each is already a lie. Induction on remaining depth proves the replay tests both adaptive strategy existence and impossibility, not merely the behavior of a search heuristic.

```js
function budget(e) {
  const memo = new Map();
  const can = (s,k) => {
    let colors=0;
    for(let i=0;i<5;i++) if(s[i]<=e) colors|=1<<(i%2);
    if(colors!==3) return true;
    if(!k) return false;
    const key=s.join(",")+":"+k;
    if(!memo.has(key)) {
      const possible=[0,1,2,3].some(c=>[0,1].every(r=>
        can(s.map((v,i)=>Math.min(e+1,v+Number((i<=c)!==Boolean(r)))),k-1)));
      memo.set(key,possible);
    }
    return memo.get(key);
  };
  const start=[0,0,0,0,0];
  let k=0;
  while(!can(start,k)) ++k;
  return k;
}
const ans=Array.from({length:11},(_,e)=>budget(e));
if(ans.join()!=='3,6,9,12,15,18,21,24,27,30,33') throw Error(ans);
```

This addresses only membership in the raw guard of this fixture. It neither locates a good placement within its band nor yields a statement about the infinite prime wall.
