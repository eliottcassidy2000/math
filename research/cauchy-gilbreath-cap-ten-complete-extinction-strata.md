# All cap-ten hot wheel words beyond 33 gaps, by parity-death depth

The [early-death census](https://github.com/eliottcassidy2000/abstract-structures/blob/ff29a3ee571ec288259618372a645a6cd330fa66/concepts/local-update-global-read/gilbreath-cap-ten-early-parity-death-33-gap-cutoff.md) handled depths at most ten. [Nemenyi's frontier](https://github.com/eliottcassidy2000/math/blob/9e29d8072660511c16786f7b3f3d72d8f59e4ff2/research/nemenyi-gilbreath-cap-ten-frontier-four-admissible-words.md) found four oriented 46-gap words, and [Littlewood's late case](https://github.com/eliottcassidy2000/math/blob/88688aac05f7c4496cceaec4d60e7b27e7ba4438/research/littlewood-gilbreath-cap-ten-death31-forty-gap-cutoff.md) gives 40 at depth 31. Here is the complete intervening distribution by *first* parity extinction, with an independent search anchored at the marked carry cone rather than sweeping all valid words.

Use half-gaps 1,…,5, and call a word admissible if its ordinary prime offsets omit a residue modulo every prime. A hot apex is an exact integer apex greater than 1. After 33 gaps the only surviving hot words have apex 2, and their extinction depths and counts are:

| First extinction | Greatest gap count | Number of oriented words with more than 33 gaps | With three active carry marks |
|---:|---:|---:|---:|
| 18 | 38 | 520 | 32 |
| 23 | 37 | 70 | 10 |
| 25 | 39 | 40 | 2 |
| 27 | 46 | 244 | 0 |
| 28 | 38 | 32 | 0 |
| 29 | 34 | 2 | 0 |
| 31 | 40 | 16 | 0 |

Every word not in the final column has exactly one active carry mark. Thus genuine three-term competition in the wheel occurs in 44 oriented words beyond length 33, only at death depths 18, 23 and 25. [Erdős's independent spectrum](https://github.com/eliottcassidy2000/math/blob/2160870f95b321292687a1ad7d83d960a28f868b/research/erdos-gilbreath-cap-ten-parity-death-spectrum.md) agrees about the frontier and classifies the shorter strata too.

Total 924 distinct oriented words, with four at the overall 46-gap frontier, all at extinction 27. The depth-24 stratum is especially deceptive: 2,878 apex-2 words above length 33 survive the 13-wheel, some with length 55, but **none** survives all larger prime tests. Lengths at most 33 were not counted in this table. The output is wheel admissibility, not prime realization.

## Why an anchored search is exhaustive

By the [height-3 pentagon cutoff](https://github.com/eliottcassidy2000/math/blob/0208ad50dc1a2bf8d4bfaae670a0a10132903cc5/research/hadamard-gilbreath-cap-ten-complete-wheel-pentagon-census.md) and the [named Pascal carry rule](https://github.com/eliottcassidy2000/math/blob/d22c66dff9c2236e6c6861b78fa633bbdda6998f/research/shannon-gilbreath-cap-ten-32-periodic-hot-parity.md), there is no apex 3 beyond 31 gaps; after 33 gaps, a hot word must have apex 2 and first extinction s∈[11,31]. It has at least one active s-gap cone whose first differences are all 1 or 4, whose own Pascal apex is odd, and whose starting index j is a binary submask of n−s. Such cones walk on the pentagon 1–2–3–4–5–1, with no repeated adjacent vertex.

Enumerate those cones with rooted unit labels modulo W=30030. Given the cone's s parity bits there is a unique extension of the parity tape both ways under the recurrence Δ^s=0: the coefficient of each endpoint is 1. Extend the sizes, not just the bits, in both directions while keeping the same prime-offset residues. Each side can be searched using only the last s bits (or first s to the left) and current site residue mod W. This search terminates without a depth guess: in each period of the wheel the gap between reduced residues 1 and 17 is 16, which no allowed step can cross. Both walks are strictly monotone in the physical offsets in their respective search directions.

Combine the two sides and retain the named submask condition. Evaluate the full integer triangle; deduplicate by oriented word, not by base-wheel start or cone. The witness already guarantees that Δ^(s−1) is nonzero, so no accepted word belongs to an earlier extinction stratum. Finally test residue coverage at larger primes. The maximum possible enclosing length found before the apex or named submask tests was 64; hence primes through 61 suffice, and the replay includes 67 as well. Checking omitted classes at the additional primes after eliminating the base wheel is exact by CRT. A separate trial-division check found no cap-ten run of more than 29 gaps starting at a prime ≤67, so actual prime labels that equal a wheel prime cannot supply an exception to the 46-gap upper bound.

## Compact reproducible census (JavaScript)

```js
const W=30030, Q=[2,3,5,7,11,13], extra=[17,19,23,29,31,37,41,43,47,53,59,61,67];
const good=Uint8Array.from({length:W},(_,x)=>+Q.every(p=>x%p));
const moves=[[],[2,5],[1,3],[2,4],[3,5],[4,1]];
function parity(n){n^=n>>>16;n^=n>>>8;n^=n>>>4;return (0x6996>>>(n&15))&1;}
for(let s=11;s<=31;s++){
  let A=0,B=0,C=0;
  for(let i=0;i<s;i++){
    if((i&s)===i) A|=1<<i;
    if(((i+1)&s)===i+1) B|=1<<i;
    if((i&(s-1))===i) C|=1<<i;
  }
  const low=2**s-1, L=new Map(),R=new Map(), seen=new Set(), tally={}, marks={};
  const step=(g,d)=>{
    const b=parity(g&(d>0?A:B));
    return [b,d>0?(g>>>1)|(b<<(s-1)):((g<<1)|b)&low];
  };
  function maxrun(v,g,d){
    const m=d>0?R:L, key=v+W*g;
    if(m.has(key)) return m.get(key);
    const [b,w]=step(g,d); let t=0;
    for(let h=b?1:2;h<=5;h+=2){
      const u=(v+W+d*2*h)%W;
      if(good[u]) t=Math.max(t,1+maxrun(u,w,d));
    }
    m.set(key,t);return t;
  }
  function paths(v,g,d,need,work,cb){
    const n=work.length;
    if(n>=need) cb(work);
    const [b,w]=step(g,d);
    for(let h=b?1:2;h<=5;h+=2){
      const u=(v+W+d*2*h)%W;
      if(good[u]&&n+1+maxrun(u,w,d)>=need){
        work.push(h);paths(u,w,d,need,work,cb);work.pop();
      }
    }
  }
  function carry(l,r,b,g){
    const q=maxrun(r,b,1);
    if(s+q+maxrun(l,b,-1)<=33)return;
    paths(l,b,-1,34-s-q,[],ls=>{
      paths(r,b,1,34-s-ls.length,[],rs=>{
        const n=s+ls.length+rs.length, j=ls.length;
        if((j&(n-s))!==j)return;
        if(n>64) throw Error("extend wheel certificate");
        const w=ls.slice().reverse().concat(g,rs), key=w.join("");
        if(seen.has(key))return;
        seen.add(key);
        let a=w.slice();
        for(let t=1;t<n;t++)for(let i=0;i<n-t;i++)a[i]=Math.abs(a[i+1]-a[i]);
        if(a[0]!==2)return;
        const pts=[0];
        for(let h of w)pts.push(pts.at(-1)+2*h);
        if(extra.every(p=>p>n+1||new Set(pts.map(t=>t%p)).size<p)){
          tally[n]=(tally[n]??0)+1;
          let hits=0,m=n-s;
          for(let y=0;y<=m;y++)if((y&m)===y){
            let hot=true;
            for(let t=y+1;t<y+s;t++)if(![1,4].includes(Math.abs(w[t]-w[t-1]))){hot=false;break;}
            hits+=+hot;
          }
          marks[hits]=(marks[hits]??0)+1;
        }
      });
    });
  }
  function cone(l,r,b,g){
    const n=g.length;
    if(n===s){if(parity(b&C))carry(l,r,b,g);return;}
    for(let h of moves[g.at(-1)]){
      const v=(r+2*h)%W;if(!good[v])continue;
      g.push(h);cone(l,v,b|((h&1)<<n),g);g.pop();
    }
  }
  for(let l=1;l<W;l++)if(good[l])for(let h=1;h<=5;h++){
    let r=(l+2*h)%W;if(good[r])cone(l,r,h&1,[h]);
  }
  console.log(s,tally,marks);
}
```

The [address-versus-survival atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) supplied the choice to carry the actual witness index, not just a cone count. Older analogies revisited: [October native-tail recursion](../05-knowledge/results/collatz_native_tail_recursion_20261013c.md) demands the boundary be on the same child before continuing; [September two-copy Fibonacci audit](../05-knowledge/results/fibonacci_two_copies_collatz_20260926.md) separates a lexicographic representative from enumerating all oriented words; [the cyclic-temperature observer ladder](../01-canon/theorems/THM-2013-coordinates-for-the-continuum-cyclic-temperature.md) separates a coarse class from finer named counts. Those are workflow analogies, not arithmetic inputs. The first missing prime theorem is actual consecutive realization of a wheel extremizer, and bounded gaps alone do not control the wall from 2.
