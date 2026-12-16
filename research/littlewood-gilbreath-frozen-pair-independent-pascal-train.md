# The frozen 210 pair can grow to six blocks under cap 560

Start with the [sharp width-eight mixed pair](https://github.com/eliottcassidy2000/math/blob/20881af7cd8963630150a9b01d18cf24f0ce8e5d/research/gilbreath-mixed-pascal-mask-common-first-hit-admissible.md): four pairs (50,10) followed by eight copies of 210. Freeze these sixteen gaps. On each subsequent width-eight block choose a *new* even physical marked gap D. A(D) is (D,10) repeated four times (D>10), or F(D) is eight copies of D (D>0). In particular the increments D−10 need not be multiples of the original multiplier 40. This is a different family from the [shared-scale, two-hit search](https://github.com/eliottcassidy2000/math/blob/6bf2aa626c29a3db2239e20eb684d9b1631b1ea5/research/gilbreath-three-mixed-masks-two-local-first-hits.md).

The exact minimum of the largest gap is:

| Blocks in total | Cap | One optimal continuation after the frozen pair |
| ---: | ---: | --- |
| 3 | 210 | A(140) |
| 4 | 560 | A(560), A(200) |
| 5 | 560 | A(560), A(200), A(470) |
| 6 | 560 | A(560), A(200), A(470), A(410) |
| 7 | 680 | A(560), F(420), A(680), A(620), A(350) |

The cap-210 continuation is unique, but if you commit to its A(140), a fourth block first becomes possible at cap 830, with A(830). Choosing a larger third mark is cheaper overall. No train reaches eight blocks with cap 1000. The original threshold-50 first exceedance stays at depth eight (value 160) throughout, since its input cone ends on the first mark of block two. No further local first hits are imposed; e.g. A(140) does not give a depth-eight exceedance above 210 from the start of block two. The result is about admissibility and does not establish consecutive-prime realization or the Gilbreath wall.

## The short seam test

For each prime p keep the omitted residue set H_p of all prefix offsets and the seam position z modulo p. For a proposed block remove from H_p its new addresses. For A(D), these addresses are z+j(D+10) for 1≤j≤4 and z+D+j(D+10) for 0≤j≤3. For F(D) they are z+jD for 1≤j≤8. The test is whether each H_p stays nonempty. Keep z: separate admissibility of each block does not imply admissibility of the union. CRT then permits a common start avoiding zero for all primes no larger than the number of offsets. Larger primes cannot be filled.

At cap 210 the prefix wheels 2,3,5,7 leave A(140), A(200), F(210) for the third block. The last two fill 11,13 and 17. After A(140), those first four wheels leave A(50), A(200), F(210); all three fill 17. This is a small certificate for why the one cheap extension cannot be extended cheaply again.

## Exact finite replay

No cap greater than 1000 is needed to prove the displayed minima. Generate all extensions up to that cap and prune an inadmissible prefix, since a filled residue wheel stays filled after adding addresses. Only primes through the number of offsets can matter at a new prefix.

```js
const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>1};
const ps=N=>Array.from({length:N-1},(_,i)=>i+2).filter(prime);
const base=[50,10,50,10,50,10,50,10,...Array(8).fill(210)];
const ext=(s,d)=>Array.from({length:8},(_,j)=>s==='A'&&j%2?10:d);
function offs(g){const a=[0];for(const d of g)a.push(a.at(-1)+d);return a;}
function bad(g){const a=offs(g);return ps(a.length).filter(p=>new Set(a.map(x=>x%p)).size===p);}
function children(g,cap){
const ans=[];
for(const s of ['A','F'])for(let d=s==='A'?12:2;d<=cap;d+=2){
const h=g.concat(ext(s,d));if(!bad(h).length)ans.push([s,d,h]);
}return ans;
}

function stats(cap,max=8){let level=[[[],base]];let out=[];for(let n=3;n<=max&&level.length;n++){level=level.flatMap(([w,g])=>children(g,cap).map(([s,d,h])=>[[...w,s+d],h]));let best=Math.min(...level.map(([w])=>Math.max(210,...w.map(z=>+z.slice(1)))));out.push([n,level.length,best,level.filter(([w])=>Math.max(210,...w.map(z=>+z.slice(1)))===best).map(z=>z[0])]);}return out}
const got=stats(1000,8);
if(String(got.map(([n,c,b])=>[n,c,b]))!=="3,4,210,4,6,560,5,6,560,6,7,560,7,4,680,8,0,Infinity")
  throw Error(JSON.stringify(got));
const cheap=children(base,210);
if(cheap.length!==1||cheap[0][0]!=='A'||cheap[0][1]!==140)throw Error("third");
const next=children(cheap[0][2],830);
if(next.length!==1||next[0][0]!=='A'||next[0][1]!==830)throw Error("fourth");
```
