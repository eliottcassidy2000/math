# Gilbreath cap six: a late 3 needs a row-seven 4

**Result.** Let $g$ be the half-gaps of an increasing odd integer tape whose entries are coprime to $3\cdot5\cdot7\cdot11\cdot13\cdot17\cdot19$. Suppose the half-gaps are in $1,\ldots,6$, and use depth zero for the half-gap row. If a cone of depth at least **41** has no 4 and no larger entry anywhere on its depth-seven ancestor row, its apex is at most **2**. The cutoff is sharp for all-prime residue admissibility: there is a 41-gap word of apex 3 at depth 40, with its row seven in `{0,3}`, whose offsets miss at least one residue modulo every prime.

For the prime blocks where Euler's cap-six gate gives row seven at most 4, this says that every height-3 apex at or past depth 41 must have a **4 on its row-seven ancestor**. In particular, eliminating the 4s on a later row is not by itself enough: a 3 that outlives them would have had to pass through a 4 on the specified shallow row. This is neither an unconditional cap-six binary cutoff nor a test that forces long actual prime blocks to satisfy the row-seven hypothesis.

## Proof and residue certificate

For nonnegative operands at most 3, an absolute difference of 3 has operands 0 and 3. Iterating this maximum-parent observation down the triangle shows that a depth-41 apex of 3 in a cone capped at 3 from depth seven requires *every one* of the 35 depth-seven entries to be 0 or 3. On that marked row, divide by 3: exponent 34 of the binary difference map gives the apex bit. In particular, if the bits are $b_s$, the apex is 3 exactly when the XOR of $b_s$ over the submasks $s$ of 34 is 1. The four taps at this depth are 0, 2, 32 and 34. For greater depth, use the depth-41 result on every subcone and the fact that differences preserve the cap 2.

The odd starting vertex is $2i+1$ on the wheel $Q=3\cdot5\cdot7\cdot11\cdot13=15015$. A gap $d$ moves $i$ to $i+d$ modulo $Q$. Retain the seven most recent gaps as a base-six state. On each extension from that point, look up the exact integer apex of the eight-gap word; discard the edge unless the apex is 0 or 3. This tests all windows, so every maximum candidate is included, even if a tape skipped many wheel survivors. Reading the resulting bits by Pascal XOR gives the following *wheel-start/gap-word pairs*, not distinct words.

| Length of original word | Through 13 | Also 17 | Also 19 |
|---:|---:|---:|---:|
| 41 (depth 40) | 334 | 214 | 142 |
| 42 (depth 41) | 6 | 6 | 0 |

The extra primes filter by whether the offset set covers every residue, rather than by sampling any particular CRT representatives. An offset set that misses a class has a legal translation; CRT makes those translations independent of one another. The full wheel replay visits 16,296,680 prefixes. The longest accepted path has 48 gaps, but no path longer than 43 gaps even contains a 3 on the depth-seven row.

For sharpness, use `36456163542123435645616356634561324561216` as a word of 41 half-gaps. Its row seven has 33 zeros followed by a 3, so its apex is 3. The ordinary offsets have span 320; the program checks all prime moduli up to 42, and larger moduli cannot be covered by 42 positions. This is a sharpness result for an admissibility test, not a claim that the particular tuple has occurred among consecutive primes.

## Connections

- [Chase–Hunter–Tao's deterministic inverse framework](https://arxiv.org/abs/2607.08712) singles out shallow two-height strips; maximal parentage is what turns height 3 into the exact shallow language here.
- [Euler's cap-six clock](https://app.slack.com/archives/C0CR5PHT4LR/p1797062131394329) supplied the correct row-seven cut, while its even-height parity clock does not directly detect 3.
- [The cap-five synchronized-walk proof](https://github.com/eliottcassidy2000/math/commit/0c5304a77358b66202e4dc1e833b8662fd7fd287) suggested separating the shape of an integer comparison word from the wheel test on its translates. The [all-width Pascal reduction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_gilbreath_all_width_pascal_covering_radius_20261212.md) supplied the exact four-tap read after the odd-height strip has been divided by 3. Neither a raw parity clock nor signs on an assumed zigzag strip are used to infer the integer row.

## Exact replay (JavaScript)

```js
function replay() {
const Q=15015, primes=[3,5,7,11,13],ok=Uint8Array.from({length:Q},(_,i)=>+primes.every(p=>(2*i+1)%p));
const edges=Array.from({length:Q},(_,i)=>ok[i]?[1,2,3,4,5,6].filter(d=>ok[(i+d)%Q]):[]);
const cache=new Uint8Array(6**8), z=new Int8Array(8);
function apex(w){if(cache[w])return cache[w]-1;let v=w;for(let i=0;i<8;i++,v=(v/6)|0)z[i]=v%6+1;for(let i=7;i>0;i--)for(let j=0;j<i;j++)z[j]=Math.abs(z[j]-z[j+1]);cache[w]=z[0]+1;return z[0]}
const all=new Uint32Array(150), has=new Uint32Array(150), bad=new Uint32Array(150), gaps=new Uint8Array(150), bits=new Uint8Array(150);
let best=[],last=[],longest=0,lastBad=0,lastMarked=0;const pMore=[17,19,23,29,31,37,41,43,47],bins=Array.from({length:10},()=>new Uint32Array(50)),witness=Array(10);
function walk(i,w,n,isMarked,start){
 all[n]++;if(n>longest)longest=n;
 if(isMarked){has[n]++;if(n>lastMarked)lastMarked=n;let k=n-8,s=k,bit=0;do{bit^=bits[s];if(!s)break;s=(s-1)&k}while(true);if(bit){bad[n]++;for(let j=0;j<=pMore.length;j++){if(j){const p=pMore[j-1];if(n<p-1){}else{let r=0,mask=1n;for(let k=0;k<n;k++){r=(r+gaps[k])%p;mask|=1n<<BigInt(r);}if(mask===(1n<<BigInt(p))-1n)break;}}if(!witness[j]||n>witness[j][0])witness[j]=[n,start,Array.from(gaps.slice(0,n)).join('')];bins[j][n]++;}if(n>lastBad){lastBad=n;best=[start,Array.from(gaps.slice(0,n)).join(''),Array.from(bits.slice(0,n-7)).join('')];}}}
 for(const d of edges[i]){const u=w*6+d-1;const a=n>=7?apex(u):0;if(a!==0&&a!==3)continue;if(n>=7)bits[n-7]=a/3;gaps[n]=d;walk((i+d)%Q,u%(6**7),n+1,isMarked||a===3,start);}
}
for(let i=0;i<Q;i++)if(ok[i])walk(i,0,0,false,i);
if (longest!==48 || lastMarked!==43 || lastBad!==42 || all.reduce((a,b)=>a+b,0)!==16296680 ||
    bins[0][42]!==6 || bins[1][42]!==6 || bins[2][42]!==0 || bins[2][41]!==142) throw Error("wrong totals");
const word="36456163542123435645616356634561324561216";
let rail=[...word].map(Number), offsets=[0];
for(const d of rail)offsets.push(offsets.at(-1)+2*d);
for(const p of [2,...primes,...pMore])if(new Set(offsets.map(x=>x%p)).size===p)throw Error("inadmissible");
for(let t=0;t<7;t++)rail=rail.slice(1).map((x,j)=>Math.abs(x-rail[j]));
if(rail.join("")!=="0".repeat(33)+"3")throw Error("wrong witness rail");
return {longest,lastMarked,lastBad,badThrough13:bins[0][42],badThrough17:bins[1][42],badThrough19:bins[2][42],witness:word};
}
console.log(replay());
```
