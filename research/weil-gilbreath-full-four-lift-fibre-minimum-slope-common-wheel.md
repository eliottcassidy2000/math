# All four fixed-drift prime lifts at the least common-wheel slope

The [two-interior-run board](https://github.com/eliottcassidy2000/math/blob/3754e0d41bfd7c628fcd081ed9c4621668e8fab8/research/weil-gilbreath-two-column-full-defect-polynomial-and-fixed-drift-primes.md) A={0,1,3,4} has four possible marked lifts at separation one, on six sites. All four now occur on **actual consecutive primes** at the same unit, slope, and starting phase. The least possible slope for such a common-wheel full fibre is **5**. At this slope all six permitted starting phases modulo 210 are realized in the exact sieve.

## The fixed board and its optimal slope

Use raw offsets 2(Mi+u_i) for i=0,...,5. The four words are 001001, 001011, 011001, 011011. Their independently movable decisions are u_1 and u_4; the other four bits are fixed. The normalized third row is the four-bit XOR by [the two-shore literal collapse](https://github.com/eliottcassidy2000/math/blob/db5fa3984890bd7da10eb123284102d7ffd04c8d/research/hardy-gilbreath-two-shores-exact-pascal-after-third-row.md). The words give the four different outputs 110, 101, 000, 011 respectively. Thus neither of the two meeting addresses can be discarded.

For a common phase at each wheel prime, avoid the union of all eight candidate raw offsets. Slope M<=1 is impossible for strictly increasing raw offsets in this fibre because a 10 descent would cause a nonpositive gap. At M=2 the union exhausts the residues mod 5. At M=3 at least one required word already exhausts mod 5; at M=4 the union exhausts mod 3. These small-prime exclusions concern windows starting above the wheel primes. At M=5 the union S is
```
   {0,10,12,22,30,40,42,52}.
```
The allowable start residues are 1 mod 3, one of {1,2,4} mod 5, and one of {1,3} mod 7, as well as odd mod 2. That gives precisely **1, 31, 127, 157, 169, 199 mod 210**. Every larger prime has more than eight classes and hence misses a residue of S. Thus there is no further admissibility obstruction at the optimal slope.

This holds the root phase and the entire *candidate offset wheel* fixed. It does not say the four lists of selected primes agree position by position: the two live positions differ by 2 when one meeting choice changes, and can be distinguished if their selected residues are given.

## Actual prime replay

At starting phase 199 the four windows have all endpoints below 2,030,000:
 
| Raw word | Six consecutive primes | Literal normalized third row |
|:---|:---|:---|
| 001001 | 86929, 86939, 86951, 86959, 86969, 86981 | 110 |
| 001011 | 603739, 603749, 603761, 603769, 603781, 603791 | 101 |
| 011001 | 2026069, 2026081, 2026091, 2026099, 2026109, 2026121 | 000 |
| 011011 | 116329, 116341, 116351, 116359, 116371, 116381 | 011 |

The exact segmented parity sieve below 50 million finds all four words in each of the six possible phases. The replay further verifies every integer in the four displayed witness intervals by direct trial division. No use of Dickson is needed for the optimal-slope claim or the six finite fibres. The argument distinguishes actual adjacency from a permitted phase.

For any specified finite expanded wheel, Dickson would yield a full fibre at this *same* slope by choosing a common safe phase for S at each prime. Give each omitted even offset of each chosen word a fresh guard prime above 52, and use CRT separately for the four words. The retained affine forms remain admissible; for large successful translations all omitted sites are composite. This extends [Fermat's one-selector common-wheel argument](https://github.com/eliottcassidy2000/math/blob/227c9dfa1d8433ba51d07fee457d6fc45c2bc7f0/research/fermat-gilbreath-one-bit-same-wheel-shore-collision.md) to a two-selector board. It does not give a uniform scale or a leading-wall result.

The [wheel-forced bond polynomial](https://github.com/eliottcassidy2000/math/blob/d4e46b179e202a8cc082fad76fc8d28fed1a8b72/research/erdos-gilbreath-wheel-forced-bonds-defect-polynomial.md) filters an individual word; the common-phase optimization filters the *union of all candidate cells*. [Hadamard's selected marginal collision](https://github.com/eliottcassidy2000/math/blob/f2291418e656ff47d53647bfb32135faa778b5a3/research/hadamard-gilbreath-three-shadow-integral-trades.md) instead matches histograms of already selected boards and is not asserted here. The [minimal guard panel](https://github.com/eliottcassidy2000/abstract-structures/blob/7e2b1793a203b4f12f6c53af18618c6b4bd5b142/concepts/marked-path-jet-comparison/gilbreath-joint-prime-panels-three-pin-shores.md) describes yet a third constraint, the covered omitted sites.

```js
function scan(){
const U=50000000, buf=new Uint8Array(U>>1), p=[];
for(let n=3;n<U;n+=2)if(!buf[n>>1]){p.push(n);if(n*n<U)for(let j=n*n;j<U;j+=2*n)buf[j>>1]=1;}
const targets=["001001","001011","011001","011011"],best=new Map();
for(let i=0;i+5<p.length;i++){
 const s=(p[i+5]-p[i]-2)/10;
 if(!Number.isInteger(s)||s<2)continue;
 let u="";
 for(let j=0;j<6;j++){let b=(p[i+j]-p[i])/2-s*j;if(b!==0&&b!==1)break;u+=b;}
 let at=targets.indexOf(u);if(at<0)continue;
 let k=s*210+p[i]%210,t=best.get(k);
 if(!t){t=Array(4).fill(null);best.set(k,t);}
 if(!t[at])t[at]=p.slice(i,i+6);
}
let d=[...best].filter(e=>e[1].every(Boolean)).sort((a,b)=>a[0]-b[0]);
return {total:p.length,full:d.slice(0,8),slope5:[...best].filter(e=>e[0]>=1050&&e[0]<1260).sort((a,b)=>a[0]-b[0])};}
const z=scan(),m5=z.full.filter(([k])=>Math.floor(k/210)===5);
if(m5.map(([k])=>k%210).join()!=="1,31,127,157,169,199")throw Error("phase");
const g=m5.find(([k])=>k%210===199)[1];
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
for(const p of g)for(let x=p[0];x<=p[5];x++)if(prime(x)!==p.includes(x))throw Error("adjacency");
if(g.map(p=>p[0]).join()!=="86929,603739,2026069,116329")throw Error("roots");
```
