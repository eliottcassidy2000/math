# Raw small-gap runs have finite sharp wheel ceilings

The [cap-three observer](https://github.com/eliottcassidy2000/math/blob/54dd9a1657b7dab277bc4b48db01fec860271de5/research/littlewood-gilbreath-cap-three-two-boundary-observability.md) allows arbitrary inputs in {0,1,2,3}. Here is a restriction on substituting actual **raw** prime half-gaps, before taking any differences. Above prime 19:

| Raw gap bound | Maximum possible run in actual primes (upper bound) | Admissible tapes at the upper bound | Spans |
|---|---:|---:|---|
| 6 | 19 prime positions, hence 18 gaps | 6 | 76 (two), 78 (four) |
| 8 | 41 prime positions, hence 40 gaps | 6 | 188 (all six) |

The six tapes in each row form three reflection pairs. Each is admissible at every prime, so the upper bounds are attained infinitely often **conditional** on the prime-tuple conjecture of [Hardy and Littlewood](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/5327-11511_2006_Article_BF02403921.pdf). The unconditional statements are the upper bounds and the finite tape classification. An odd-prime half-gap is never zero. Thus there cannot be a raw terminal cap-three phase of arbitrary width, even before asking which inputs a controller needs.

## Why the wheel certifies the bound

In one cyclic period of W=2·3·5·7·11·13·17·19=9699690, mark the coprime residues. Consecutive marked integers more than G apart are barriers to any prime chain with gaps ≤G above 19. A chain lies in one contiguous wheel component, so its cardinality is no larger than that component's. The finite exact scan below finds 32 top components at G=6 and six at G=8; at the maximum a chain must fill every site of its component. Normalize by subtracting the first site and deduplicate to get the sets of ordered tapes. For admissibility only primes ≤ the tape cardinality need checking: a tuple of k points cannot occupy all residues of a larger prime. All six profiles in each row pass these remaining checks. If an admissible maximal tape occurs in primes, the points are automatically consecutive: every possible prime between its endpoints is already one of those wheel sites. Therefore Hardy–Littlewood would also give a main term for the combined count, the sum of the six singular series times the logarithmic integral of order 19 or 41, respectively. This exact finite reduction is separate from the conjectural prime correlation.

## Reproduction

```js
const W=9699690, small=[2,3,5,7,11,13,17,19];
const m=new Uint8Array(W).fill(1);
for(const p of small) for(let i=0;i<W;i+=p) m[i]=0;
const r=[]; for(let i=1;i<W;i++) if(m[i]) r.push(i);
for(const [G,K] of [[6,19],[8,41]]) {
  let max=0, count=0, block=[], shapes=new Map();
  const j=r.findIndex((x,i)=>r[i+1]-x>G);
  if(j<0) throw Error("missing barrier");
  const at=n=>r[n%r.length]+W*Math.floor(n/r.length);
  for(let t=1;t<=r.length;t++){
    const n=j+t,x=at(n); block.push(x);
    if(at(n+1)-x<=G) continue;
    max=Math.max(max,block.length);
    if(block.length===K){count++;const a=block.map(x=>x-block[0]);shapes.set(a.join(),a);}
    block=[];
  }
  if(max!==K || shapes.size!==6 || count!==(G===6?32:6)) throw Error("wheel");
  for(const a of shapes.values()) {
    for(const p of [...small,23,29,31,37,41])
      if(p<=K && new Set(a.map(t=>t%p)).size===p) throw Error("inadmissible");
    const rev=a.map(x=>a.at(-1)-x).reverse().join();
    if(rev===a.join() || !shapes.has(rev)) throw Error("reflection");
  }
  console.log(G,max,count,[...shapes.values()]);
}
```

A separate odd-integer Eratosthenes scan through 100,000,000 (starts >19) saw only 16 positions for cap six, first and uniquely at 23–89, and 22 for cap eight, at 23–113. The small-prime prefix below the threshold is exceptional: it has runs from 2 to 89 (24 primes) and from 2 to 113 (30 primes), respectively. This shows why the small primes being removed from the wheel must be excluded explicitly from the theorem. These ceilings do not transfer through absolute differencing: two arbitrarily large gaps can have a small difference, so controls at positive depth and the leading-one conjecture remain open.
