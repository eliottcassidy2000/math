# Exact clean two-contact read density is half the inverse-motif covering density

**Result.** For a fixed nonconstant binary causal stencil P with P(0)=1, let T be the order of z modulo P and B=(1+z^T)/P. Let ρ be the minimum density of a periodic set hitting every translate of supp(B) on the integer line. On a length-n binary tape, with at most two stencil contacts and a clean raw-bit or pair-XOR query, detecting zero has optimal complexity ρn/2+O_P(1). This is true even adaptive, and achieved by a fixed bank. The same fixed bank recovers at most one contact. It is not a noisy sharp constant, full recovery of two contacts, or a claim about prime-gap patterns.

The result starts from [Hadamard's compact inverse witness](https://github.com/eliottcassidy2000/math/commit/362e325a8ed225829e3b055090a60991e385c3a6) and the [marked XOR register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-k4-xor-and-gilbreath-even-block-restart.md). A pair-XOR is a marked comparison, so touching a witness is necessary but two touched sites can cancel. The new point is paying only bounded extra reads to repair these cancellations.

## Periodic covering and the adaptive lower bound

For d=max supp(B), store the last d bits of the hitting-set indicator while appending a new bit and checking the just-completed translate constraint. This gives a finite directed graph with transition weight equal to the appended bit. Its minimum cycle mean is ρ: repeating a directed cycle produces an allowed periodic hitting set, and deleting cycles from a long path shows that any finite valid indicator costs at least ρ times its length minus O_P(1). For d=0 this is just the all-ones indicator. Thus the infimum over periods is attained.

On the all-zero branch of any exact detector, every permitted compact tape z^j B (j+T<n) must be distinguished. Its two nonzero contact addresses are j and j+T. The union of queried endpoints therefore hits each translate in the usable interval. At least ρn−O_P(1) distinct endpoints are needed, and a query reads at most two endpoints. This applies to adaptive protocols along that branch.

## Fixed matching, then bounded repair

Choose an optimal periodic hitting set in the tape. Pair its sites in a uniform random perfect matching, with at most one excluded site pinned by a raw query to make the matched set even. Let M be the number of matched sites, with M=ρn+O_P(1). Read the XOR on every pair. Also pin the first four matched sites and the final 2T raw sites (for small n just read the tape).

Consider a nonzero tape with at most two contacts, at a and possibly b>a; if there is only one, put b=n. Before b its nonzero response is the truncated sum of the disjoint complete motifs z^(a+iT) B. In particular if b−a≥hT, there are at least h distinct hits on the full periodic hitting set. For a tape with only two 1s on the *matched* set the full hitting set has at most three 1s, so b−a<4T. There are O_P(n) such tapes. A tape with no 1 on the matched sites is caught by these pins. If b−a≥T, its first complete motif hits the periodic cover, and that hit must be the pinned unpaired site. If b−a<T and b>n−T, the contact at a is among the last 2T sites. Otherwise the full final length-T block lies in the periodic tail from two short-spaced contacts. That tail is nonzero: a zero tail would make z^a(1+z^(b−a))/P a polynomial, contradicting the minimal order T. A one-contact tape with b=n and b−a<T has its leading 1 in the pinned suffix.

Among inputs passing all raw pins, the number q of selected 1s cannot exceed M−4 because the first four matched sites are zero. Odd q automatically fails a matching. For even q the exact probability that all matching pairs have equal bits is
```
(q−1)!! (M−q−1)!! / (M−1)!! .
```
For q=2 this is 1/(M−1), and there are only O_P(n) such inputs as proved above. For 4≤q≤M−4 the ratio is maximized at an endpoint (successive ratio (q+1)/(M−q−1)); it is ≤3/[(M−1)(M−3)]. There are O(n²) candidate inputs in total. Thus the expected number of missed nonzero inputs is O_P(1). Choose a matching no worse than its mean, and for each remaining missed tape add a raw pin where it is one. The bank costs M/2+O_P(1) and is fixed before observing any answer. Conditional expectation also gives a deterministic search by enumerating the O(n²) tape candidates. Two different tapes with ≤1 contact have a nonzero difference with ≤2, so the same linear read bank identifies them.

## All Pascal stencils and a non-tiling difference

For P=(1+z)^r let T be the smallest power of two ≥r. The support of B is the set of submasks of T−r. In Z/T, its complementary digit submasks C give B+C as a unique representation of every residue: the binary digits are disjoint. Thus the periodic set with residues −C hits each translate exactly once, while counting incidences gives ρ≥1/wt(B). The clean detection rate is exactly 1/(2 wt(B)) = 2^(−1−popcount(T−r)). E.g. r=5 gives 1/8.

For P=1+z+z²+z⁴, T=7 and B=1+z+z³. Here ρ=2/5, not 1/3. Gaps between consecutive hitting sites are at most four (a longer gap misses the translate starting immediately after its first endpoint). A gap of three must be followed by a gap of one, by the translate starting one past the first endpoint; a gap of four forces the same by the translate starting two past. These long gaps pair injectively with the following gap, so the mean gap is at most 5/2. The periodic residues 0,1 mod 5 attain it. The fixed/adaptive detector costs n/5+O(1), improving the information lower bound that merely counts three sites per compact witness. The compact support's actual shape, not its cardinality, is the invariant.

## Exact verification

The replay checks 136,089 tapes on 27 finite boards (Pascal depths 1–8 and the non-tiling example), by constructing a bank with repair pins and exhaustively checking the allowed inputs. The asymptotic bound is from the proof, not the replay.

```
const pop=x=>x?1+pop(x&(x-1)):0;
let queries=0,tapes=0,instances=0;
function run(n,P,p,H){
 const sel=Array.from({length:n},(_,i)=>i).filter(i=>H.includes(i%p));
 const pins=new Set([...sel.slice(0,4),...Array.from({length:Math.min(n,16)},(_,i)=>n-1-i)]);
 let seed=100+n+P;
 function rng(m){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%m;}
 for(let i=sel.length-1;i>0;i--){const j=rng(i+1);[sel[i],sel[j]]=[sel[j],sel[i]];}
 if(sel.length&1)pins.add(sel.pop());
 let pair=[];for(let i=0;i<sel.length;i+=2)pair.push([sel[i],sel[i+1]]);
 const X=[];for(let j=0;j<n;j++){
  const x=new Uint8Array(n);for(let i=j;i<n;i++){
   let y=Number(i===j);for(let d=1;d<=i&&2**d<=P;d++)if(P>>d&1)y^=x[i-d];x[i]=y;
  }X.push(x);
 }
 function seen(x){return [...pins].some(i=>x[i])||pair.some(([u,v])=>x[u]^x[v]);}
 for(let a=0;a<n;a++)for(let b=a+1;b<=n;b++){
  const x=b===n?X[a]:X[a].map((v,i)=>v^X[b][i]);
  if(!seen(x)){const i=x.indexOf(1);if(i<0)throw Error("causal");pins.add(i);}
  if(!seen(x))throw Error("miss");
  tapes++;
 }
 queries+=pair.length+pins.size;instances++;
}
for(const n of [64,96,129]){
 for(let r=1;r<=8;r++){
  let P=0;for(let i=0;i<=r;i++)if((i&r)===i)P|=1<<i;
  const T=2**Math.ceil(Math.log2(r)),F=(T-1)^(T-r);
  const H=Array.from({length:T},(_,i)=>i).filter(i=>(i&F)===i).map(i=>(T-i)%T);
  if(H.length*2**pop(T-r)!==T)throw Error('tile');
  run(n,P,T,H);
 }
 run(n,0b10111,5,[0,1]);
}
console.log({tapes,instances,queries});
```
