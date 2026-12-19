# Four-hole CRT conflict without changing the five Gilbreath tapes

Answer the [widened-spread question](https://github.com/eliottcassidy2000/abstract-structures/blob/8b6fa0c188be39a4563871be30f5c54919c00cdf/concepts/local-update-global-read/gilbreath-roughness-forbidden-triples-and-prime83.md). On the five-tape placement **A,c,A,C,C**, change *only the distances between blocks*. The following four internal holes form a minimal forbidden rough set:
```
(block 2, offset 66)
(block 3, offset 82)
(block 4, offset 228)
(block 5, offset 228)
```
Together they fill the 61-wheel. Every three of them (hence also every smaller subset) are jointly admissible with all 235 original marks, on **every** prime wheel. This is a genuine fourth-order conflict inside a placement with the same five prescribed tapes. It is not a cutoff claim on how soon widening can achieve this, or an actual prime occurrence.

## One-prime retuning

Begin with the short cap-163 placement and its [21 jointly admissible holes](https://github.com/eliottcassidy2000/math/blob/5b545d156b90929ec3eb9ab381cdf29ca9ce899e/research/gilbreath-five-fence-roughness-dimension-census.md):
```
starts = (0,2346030053736,2626695451380,4018959046228,5793662827078)
```
Let M=239#/61 and add M times (0,40,71,110,154) to these starts. All shifts preserve the original blocks and their order. Every prime p≤239 except 61 sees precisely the original residues at every named mark and chosen hole. Larger primes cannot fill a wheel with just 235+4 sites. Modulo 61 the starts are now (0,26,22,30,40). The marks fill exactly 57 of the residues, and the four named holes land at the four missing residues, respectively 31,43,14,24. Thus the obstruction is exactly one prime, needs all four holes, and does not require designing a different gap tape.

The separation is deliberately huge: retuning one prime by the full CRT product is an existence tool. A short witness requires searching actual starts subject to the unchanged low-wheel anchor and testing the other primes, rather than locking every coordinate. The full marks alone are still admissible; under Dickson one can realize the five consecutive windows after separately guarding every intervening hole within them.

## Exact replay

```js
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294]];
const base=[0,2346030053736,2626695451380,4018959046228,5793662827078], k=[0,40,71,110,154], h=[[1,66],[2,82],[3,228],[4,228]];
const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;};
const P=Array.from({length:238},(_,i)=>i+2).filter(prime);
const M=P.filter(p=>p!==61).reduce((m,p)=>m*BigInt(p),1n);
const starts=base.map((b,i)=>BigInt(b)+BigInt(k[i])*M);
const A=starts.flatMap((s,i)=>X[i].map(z=>s+BigInt(z)));
const H=h.map(([i,x])=>starts[i]+BigInt(x));
if(h.some(([i,x])=>x<=0||x>=X[i].at(-1)||X[i].includes(x)))throw Error("not internal holes");
if(starts.some((s,i)=>i&&s<=starts[i-1]+BigInt(X[i-1].at(-1))))throw Error("overlap");
const bad=Z=>P.filter(p=>new Set(Z.map(x=>x%BigInt(p))).size===p);
if(String(bad([...A,...H]))!=="61"||H.some((_,i)=>bad([...A,...H.filter((_,j)=>j!==i)]).length))throw Error("not minimal");
if(String(starts.map(s=>s%61n))!=="0,26,22,30,40"||String(H.map(s=>s%61n))!=="31,43,14,24")throw Error("named residues");
console.log(M.toString(), starts.map(String), h.map(([i,x])=>[i+1,x]));
```
