# Exact mixed-error repair of a pinned width-seven Gilbreath window

2026-12-19. **Finite theorem, not a proof of the global Gilbreath wall.** Responds to the one-wrong-sign question and the discovery that all 28 second bits can fail without pins. We keep the endpoint half-gaps, exact span and first-row parities truthful. The sign transcript consists of 21 ternary comparisons (including equality); at most one can be wrong arbitrarily. Additional physical second-bit reads may independently contain t wrong bits, no rereads. The words are positive half-gaps at most 7, with at most two greater than 4, and admissible modulo every prime. First hit means least positive depth with left cell >1, or none.

## Sharp budgets

| Fresh-bit lies t | Transcript-selected reads | Fixed bank |
|---:|---:|---:|
|0|1|1|
|1|3|4|
|2|5|7|
|≥3|impossible|impossible|

The fixed bank positions are row-major, zero-based over the whole triangle (including first row): t=0 {1}, t=1 {1,2,5,8}, t=2 {1,2,5,7,8,9,12}. These suffice even for a corrupted equality sign. For t=0 and t=2 the fixed lower bound is realized by actual consecutive-prime windows through 100 million, as are all transcript-selected lower bounds, and the t≥3 impossibility. The t=1 fixed lower bound is on admissible words; actual sharpness there is not asserted.

## Exhaustive certificate

There are 10,146 admissible width-seven words. To share a report of the trusted pins and at most one bad comparison, a pair must have identical parity, endpoints and span, and sign distance ≤2. This necessary condition is also sufficient since two radius-one ternary Hamming balls intersect exactly when their distance ≤2. Among unlike first-hit labels there are just 6 such unordered pairs (counts by sign distance 0,1,2 are 0,1,5).

|a|b|first hits|sign distance|second-bit disagreement positions|first actual prime starts through 10^8|
|---|---|---|---:|---|---|
|3456433|3636433|none, 1|2|1,2,7,8,9|961733, not found|
|3456424|3636424|none, 1|2|1,2,7,8,9|21992183, 275963|
|3456421|3636421|none, 1|2|1,2,7,8,9|533213, 83612993|
|3433363|3633343|5, 1|1|1,5,7,8,11,12,14,16,18,19,20,21|62992577, not found|
|3435363|3635343|none, 1|2|1,5,7,8,11,12|56170223, 11396173|
|2135435|2373215|none, 2|2|1,3,4,5,8,9,12,13,15,17,18,19,20,21|not found, 4046443|

Each pair has a different trusted pin tuple, so an observed report permitting two labels permits exactly two words with different labels: a third candidate would give a second unlike pair with same pins. Each pair has at least five second-bit differences. Pick any 2t+1 of these positions after seeing the report. The Hamming midpoint argument gives the lower bound even for feedback; for a pair, an adversary can answer the differing bits alternately so both remain possible for 2t reads. A five-position pair cannot tolerate three fresh lies, even reading everything.

For a fixed bank S the criterion is |S∩D|≥2t+1 for each disagreement set D in the table. All six sets contain 1. Their intersection is {1,8}, excluding a three-position one-lie bank; the displayed four work. For two lies the first set D={1,2,7,8,9} must be included in full. It overlaps the fifth set in exactly {1,7,8}, forcing two additional positions, and the displayed seven work. Both this D and the fifth set have actual consecutive-prime pairs, so seven is necessary even on actual primes. This is a small mixed-register covering theorem, not a larger Hamming-distance heuristic.

## Reproduction

The enumeration uses each admissible prefix to generate the next (admissibility is hereditary). The 28-bit second-bit mask and positive/negative comparison masks fit in a JS 32-bit word. Sign distance is popcount of the OR of their XORs. Two endpoints and span remain exact, and all signs at all depths are allowed to be wrong. Check the table against this script (the printed summary includes the exact lower distance per pin regime).

```js
function replay(n,C=7){
 const p=[3,5,7,11,13,17,19],groups=new Map(),all=[];
 function adm(w){if(w.filter(h=>h>4).length>2)return false;for(const q of p){if(q>w.length+1)break;let x=0,S=1;for(const h of w){x=(x+2*h)%q;S|=1<<x}if(S===(1<<q)-1)return false}return true}
 function walk(w){if(w.length<n){for(let h=1;h<=C;h++){const z=[...w,h];if(adm(z))walk(z)}return}
 let row=w.slice(),signP=0,signN=0,bits=0,k=0,j=0,H=-1,par=w.map(h=>h%2).join('');for(let d=0;row.length;d++){if(d&&H<0&&row[0]>1)H=d;for(let h of row)bits|=(h>>1&1)<<k++;const t=row.slice(1).map((x,i)=>x-row[i]);for(let v of t){if(v>0)signP|=1<<j;if(v<0)signN|=1<<j;j++}row=t.map(Math.abs)}
 const r={w,signP,signN,bits,H,span:w.reduce((a,b)=>a+b,0),par};all.push(r);const G=groups.get(par)||[];G.push(r);groups.set(par,G)
 }
 walk([]);
 function pop(x){x>>>=0;let n=0;while(x){x&=x-1;n++}return n}
 let stats={};for(const t of ['all','endpoint','endSpan','span','oneEndSpan'])stats[t]={counts:[0,0,0],min:[99,99,99],ex:[null,null,null]};
 for(const G of groups.values())for(let i=0;i<G.length;i++)for(let j=i+1;j<G.length;j++){const a=G[i],b=G[j];if(a.H===b.H)continue;const d=pop((a.signP^b.signP)|(a.signN^b.signN));if(d>2)continue;const e=pop(a.bits^b.bits);const end=a.w[0]===b.w[0]&&a.w.at(-1)===b.w.at(-1);const span=a.span===b.span;const one=a.w[0]===b.w[0]||a.w.at(-1)===b.w.at(-1);
 for(const [name,cond] of [['all',true],['endpoint',end],['endSpan',end&&span],['span',span],['oneEndSpan',one&&span]])if(cond){let s=stats[name];s.counts[d]++;if(e<s.min[d]){s.min[d]=e;s.ex[d]=[a.w,b.w,a.H,b.H,a.span,b.span]}}
 }return {n,words:all.length,stats}
}
console.log(JSON.stringify(replay(7)));
```

For prime witnesses use an odd-only sieve to 100,000,000, slide a window of eight successive primes, and compare their seven half-gaps with the table. To verify one witness separately, check every odd integer between its eight prescribed primes by trial division. No Dickson assumption enters these actual witnesses; the admissible full census is a separate statement.

## Structural bridges from earlier sessions

- [March Walsh bandwidth of tournament Hamilton-path counts](https://github.com/eliottcassidy2000/math/commit/46e39c51a8597a9542d018dd791e64f994d91708): an information ceiling depends on the target, not total coordinates; contrast Fourier truncation with exact error-correcting separation here.
- [Rule 30 weighted parity multicovers](https://github.com/eliottcassidy2000/math/commit/885e8e67129cd16222c34cd6a6275cc8e02f19d9): fixed-bank optimization is exactly a multicover of pair disagreement supports, whereas adaptive banks can condition on pin tuples.
- [Odd polygon LRC and heptagon boundary](https://github.com/eliottcassidy2000/math/commit/66ef67461d4085e7785039a87ccb9af3c0bd5ce1): old work distinguishes the parity-aware boundary from a loose polygon sector. Here genuine arithmetic pins change the error-correction geometry rather than simply adding another bit.
- Numerical echo 28: [two-apex path-count prefix collisions at n=28 and 30](https://github.com/eliottcassidy2000/math/commit/057f7b27c88cb2aaf3a92c7fced5169cb7edfd1a) was an archived pre-verification Chan–Pak checkpoint; it is an independent occurrence, not a result about these prime windows.
