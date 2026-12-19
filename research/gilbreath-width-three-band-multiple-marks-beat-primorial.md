# Several marks beat the single-pulse primorial in a width-three Gilbreath band

The [width-three prime gate](https://github.com/eliottcassidy2000/math/blob/215bf54e0e61f754c4a98819568cc8d9ee833de4/research/cauchy-gilbreath-cap-eight-hot-words-and-width-three-wheel.md) rules out extremal apex 3 if the lower half-gap L is not divisible by 3. At 3|L, optimize the **number and placement** of upper marks, not just one placement. This is a local moving-window calculation, not the wall anchored at 2.

## Exact distinction

At width n≥2, an apex 3 with half-gaps in [L,L+3] forces all half-gaps to be L or L+3: subtract L, then apply extremal-height rigidity to the interval [0,3]. Writing the half-gaps as L+3b_i gives a scaled XOR triangle from the first difference onward. The apex is 3 iff the XOR of b_i at indices that are submasks of n−1 is 1. In particular all n sites are read when n is a power of two. If only one upper mark occurs, the prime positions split into two progressions with common difference 2L, one with at least ceil((n+1)/2) terms. Thus every odd prime up to ceil((n+1)/2) must divide L for admissibility. At width 32 that is a half-gap lower bound of 255255 for one upper mark, even before testing the remaining primes. See the [optimal one-pulse placement](./weil-gilbreath-one-pulse-best-placement-at-every-depth.md) for the general two-arm comparison.

Allowing more marks, the sharp least **admissible** baseline at width 32 is **6**, with half-gaps 6 and 9. One witness is `00010111001011000101110010010101` (ordinary span 474). The sharper **actual** obstruction at baseline 3 is that any word on ordinary gaps 6 and 12 of length at least 14 already covers a residue wheel; without requiring a hot output, no such actual window exists starting above 13. The only other smaller positive baselines at width 32 are excluded by the mod-3 gate.

For L=6, the longest admissible hot word has exactly **41 gaps**: `00100110010111010101001001110010010101011` (ordinary span 612). At length 42 all still-admissible words are cold, and at length 43 there are no admissible words, cold or hot. The test uses primes up to 43, so for starts above 43 this is also a cutoff on actual primes. It does not claim the 41-gap template occurs among them. A separate direct integer witness already among consecutive primes is the 8-gap L=3 word `00011010`, from 8393881 to 8393947, with apex 3.

The controlling resource is no longer a long progression: retaining all relative offset residues permits many upper marks to break that progression while their total Pascal parity stays odd. All-prime admissibility remains weaker than an actual prime occurrence. The composite-guard CRT construction in [the adjacency note](./gilbreath-adjacency-composite-guards-all-carry-chambers.md) would upgrade any of these templates to consecutive primes **conditional on Dickson for its guarded family**, not unconditionally.

## Exact replay

Offsets below are divided by 2 for odd-prime tests; all original offsets are even, so p=2 is automatic. At width n every prime greater than n+1 is automatic. A filled residue mask never becomes unfilled under extension, giving a complete depth-first proof. The actual witness is checked by trial division across the whole interval.

```js
function prime(x){if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;}
function audit(n,L){
 const P=Array.from({length:n-1},(_,i)=>i+3).filter(prime);
 const full=P.map(p=>(1n<<BigInt(p))-1n);
 let visited=0,deep=0,best=null;
 function next(w,u,m,z){
  visited++; deep=Math.max(deep,w.length);
  if(w.length===n){if(z&&!best)best=w;return;}
  for(let b=0;b<2;b++){
   const v=u+L+3*b, m2=m.map((q,i)=>q|(1n<<BigInt(v%P[i])));
   if(!m2.some((q,i)=>q===full[i]))
    next(w+b,v,m2,z^(b*Number((w.length&(n-1))===w.length)));
  }
 }
 next("",0,P.map(()=>1n),0);
 return {visited,deep,best};
}
function independent(w,L){
 let u=0,H=[0],a=Array.from(w,b=>L+3*Number(b));
 for(const x of a)H.push(u+=2*x);
 for(let p=2;p<=H.length;p++)if(prime(p)&&new Set(H.map(x=>x%p)).size===p)throw Error("wheel");
 while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 if(a[0]!==3)throw Error("apex");
 return H;
}
const t=audit(14,3), u=audit(43,6);
if(t.visited!==389||t.deep!==13||u.visited!==34656||u.deep!==42||audit(42,6).best)throw Error("cutoff");
independent("00010111001011000101110010010101",6);
independent("00100110010111010101001001110010010101011",6);
const H=independent("00011010",3), x=8393881;
if(H.at(-1)!==66)throw Error("span");
for(let j=0;j<=66;j++)if(prime(x+j)!==H.includes(j))throw Error("prime witness");
```
