# Break the prime wheel before running the fold-39 parity clock

**Actual consecutive primes, conditional on the specified local full-gap cap.** For supporting primes all above 7, at cap 6 there is **no fold-39 cell**; at cap 8 there is **at most one**. At cap 10 and supporting primes above 19 there are at most **44**, counting all cells before asking for constant parity. Here fold 0 is the full prime-gap row; dividing by 2 before taking differences changes none of the lengths. This strengthens the cap-6 bounds in the [two-phase fence](https://github.com/eliottcassidy2000/math/blob/d40600c94be8cc203028fcda9c530fb71248329d/research/gilbreath-actual-prime-fold39-cap6-two-phase-fence.md) and [paired-period residue graph](https://github.com/eliottcassidy2000/math/blob/5a63ce7b6a57313bf233212d205f2bd891bbf58d/research/gilbreath-fold39-paired-period-residue-graph-53.md). It does not assume the prime tape itself is periodic.

## The transfer: deletion cannot cross an oversized gap

For a squarefree wheel modulus M let the ordered points be **all integers coprime to M**. Cut between successive points whose distance is greater than C. Every chain of primes above the greatest factor of M with all gaps at most C lies inside a single component: any move across a cut is at least as long as the cut. Thus the longest wheel component in **edges** is an upper bound on the number of supporting prime gaps. This is the atlas's marked-observer principle in a monotone setting: discarding sites can shorten a connected component or break it, but cannot join across a too-wide gap. Unlike a fixed deletion-count model, this allows arbitrarily many wheel sites to be composite.

- M=210, C=6: per period the cuts are 1→11, 89→97, 113→121, 199→209, up to multiples of 210. The components with 19 gaps are [11,89] and [121,199]; the other two have 5 and 1. So even the wheel through 7 permits at most 19 supporting gaps. On the wheel through 11 the bound drops to 18 for primes above 11, but that improvement is not needed.
- M=9,699,690=19#, C=8: exactly six components per period have the maximum of 40 gaps. Their endpoint pairs are (14711,14899), (2537651,2537839), (3048161,3048349), (6651341,6651529), (7161851,7162039), (9684791,9684979). Hence at most 40−39=1 fold-39 cell. Starts at 11,13,17,19 have respectively 25,24,23,22 successive gaps at most 8 before the gap 113→127; all smaller exceptions above 7 are accounted for.
- M=19#, C=10: exactly four components have the maximum of 83 gaps; hence 83−39=44. The bound is on length of **any** row segment supported by such gaps, not a classification of constant-parity segments.

The component counts priced here are sharp on the indicated wheels, not asserted sharp on true primes. In particular the isolated cap-8 cell has not been realized among true consecutive primes by this calculation. No claim about the prime-2 boundary, windows containing larger gaps, or a uniform bound as C grows follows.

## Integer replay (JavaScript)

```js
const gcd = (x,y) => y ? gcd(y,x%y) : x;
function wheel(M, caps) {
  const r = [];
  for (let i=1;i<M;i+=2) if (gcd(i,M)===1) r.push(i);
  const N=r.length, at=i=>r[i%N]+M*Math.floor(i/N);
  return caps.map(C=>{
    const cut=r.findIndex((_,i)=>at(i+1)-at(i)>C);
    if (cut<0) throw Error("wheel has no cut");
    let a=cut+1, max=-1, end=[];
    for (let i=a;i<cut+1+N;i++) if (at(i+1)-at(i)>C) {
      if (i-a>max) { max=i-a; end=[]; }
      if (i-a===max) end.push([at(a)%M,at(i)%M]);
      a=i+1;
    }
    if (a!==cut+1+N) throw Error("period closure");
    return [max,end];
  });
}
const x=wheel(210,[6]), y=wheel(9699690,[8,10]);
if (JSON.stringify([...x,...y].map(([m,v])=>[m,v.length]))!==
    JSON.stringify([[19,2],[40,6],[83,4]])) throw Error("wheel count");
const ip=n=>{for(let d=2;d*d<=n;d++) if(n%d===0)return false;return n>1;};
for (const [s,w] of [[11,25],[13,24],[17,23],[19,22]]) {
  let last=s, k=0;
  for (let p=s+2;p<=127;p+=2) if (ip(p)) {
    if(p-last>8) { if(last!==113||p!==127||k!==w) throw Error("small start"); break; }
    last=p;++k;
  }
}
```
