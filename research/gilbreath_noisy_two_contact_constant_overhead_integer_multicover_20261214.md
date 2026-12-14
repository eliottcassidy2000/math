# Keep the integer multicover for constant-overhead noisy two-contact recovery

**PROVED for every fixed binary stencil with constant coefficient one.** With at most two contacts, s lies and e visible erasures, the worst-case adaptive reads needed for full recovery are
```
(ρ_(s+1)/2)n + O_(P,s,e)(1),
```
where ρ_d is the optimal density of a periodic integer d-hit cover of every translate of the inverse pulse. This removes the constant-overhead result's former scaling condition ρ_(s+1)=(s+1)ρ_1. In particular, it keeps the genuine mixed-multiplicity saving on non-tiling inverse motifs. It is a binary stencil result, not a statement about the sparsity of actual Gilbreath prime contacts.

Start from the [interval-doubling atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/5be69355bbc7c99c4a1fc2f1f8b1678f4c7f00d3), its [bounded clean list decoder](https://github.com/eliottcassidy2000/math/commit/18eff35f0989194fe97bbc52654f0c773c4b0722), and the [optimal noisy detection coefficient](https://github.com/eliottcassidy2000/math/commit/57ac1e5f1f25e8ebee56741b8604ddb541e20ed9). The sidecar is the **layer name of a sampled site**, not local error-correction of each query.

## Keep separately corrupted lists instead of reconstructing every comparison

Take an inverse period T with P dividing 1+z^T, and B=(1+z^T)/P. Robustly read the last 2T raw sites first. The nonzero terminal branch can recover the contacts in O(log n) reads by the existing [phase search and subtraction](https://github.com/eliottcassidy2000/math/commit/c41552aa9111869224b2988705f389b18d398ee0) (protect each search decision by constant repetition). This branch never buys the linear bank. If the terminal sites are zero, the candidate is zero or a compact train of complete length-T pulses: the two contacts a,b have b−a a positive multiple of T. Its first and last pulses have supports a+supp B and b−T+supp B respectively, and each fixed phase mod T sees a single interval of ones or the empty interval.

Choose an optimal periodic integer (s+1)-hit assignment with period H, and let Q=lcm(T,H). Split by residue mod Q, and then make as many copies of each resulting rail as its assigned integer multiplicity. Give every copy its own layer name, even if its physical queries duplicate other copies. Ask the modular-doubling interval comparisons **once per copy**, after trimming at most three terminal sites of that rail for robust direct reads. Redo any erased query until non-erased, adding at most e. There are only constantly many copies. Their total comparison bill is ρ_(s+1)n/2+O(1). Every trimmed location contributes separately to the list of possible hits, so a true endpoint pulse that is only seen in the trimmed part is still represented.

At most s copied rail transcripts contain a lie. For each transcript form the bounded list of interval candidates producing that answer word exactly; the list can be empty. On every clean copy the real interval is in that list. We need not identify which copies are clean. Each length-T pulse meets any residue mod Q at most once, so its multicover weight is the number of *distinct layer names* on which it has a hit. In particular the first pulse meets at least s+1 copies, and the last pulse independently meets at least s+1 copies. At least one copy witnessing each pulse is clean, regardless of whether the witnesses are the same copy. This is what fails if the multiplicity marks are forgotten or duplicate queries are lumped into one transcript.

For each nonempty decoded interval, feed its first marked one u into the candidate left contacts [u−T+1,u], and its last marked one v into the candidate right contacts [v+1,v+T]. Also use every robust positive trimmed site as a singleton for both lists. The clean witnesses above ensure that the true left and right contacts are in their respective lists: the first pulse hit is a first hit on its witnessing rail, and likewise for the last pulse. No assumption about the lists from corrupted copies is needed except bounded size; a comparison word outside the image of the decoder contributes nothing. Take the Cartesian product of endpoint lists, restrict to legal compact trains, and add the zero tape. This is a bounded list containing the true tape. While it has more than one candidate, robustly query a raw site on which two candidates differ and remove the inconsistent candidates. That costs O_(P,s,e)(1), and no wrong candidate can survive. The detection lower bound applies to full recovery, proving the sharp coefficient for every fixed stencil. No full-recovery claim for a fixed nonadaptive bank is made.

**Hostile non-tiling example.** For P=1+z+z²+z⁴ the inverse motif is {0,1,3} at T=7. The [integer-cover certificate](https://github.com/eliottcassidy2000/math/commit/c6dcfabfc37ded464fb753f0427c2619fa25c261) gives ρ_1=2/5 and ρ_2=3/4, achieved for two hits by the period 0111. Thus at one lie full adaptive two-contact recovery costs 3n/8+O(1), not 2n/5+O(1) from repeating the clean optimum. The rate equals noisy detection even to a bounded additive term.

**Exact finite replay.** The non-tiling example below checks 147,264 compact-train / transcript cases at n=196, including no lies and every single comparison lie. It verifies exact inclusion of each true endpoint before the final majority-filter step. The proof, not the replay, gives the constant for arbitrary n and any fixed number of lies.

```js
const T=7,H=4,n=196,B=[0,1,3],D=[0,1,1,1];
const rails=Array.from({length:28},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>j%28===i&&D[j%H]));
const k=3,L=2*k;
const deduce=Array.from({length:1<<k},()=>[]);
for(let l=0;l<L;l++)for(let r=l+1;r<=L;r++){
 let mask=0;
 for(let i=0;i<k;i++)mask|=((i>=l&&i<r)!==(k+2*i%k>=l&&k+2*i%k<r))<<i;
 deduce[mask].push([l,r-1]);
}
let checks=0,maxList=0;
for(let a=0;a<n;a++)for(let b=a+T;b<=n-2*T;b+=T){
 const on=i=>i>=a&&i<b&&B.includes((i-a)%T);
 const masks=rails.map(xs=>{if(!xs.length)return 0;let z=0;for(let i=0;i<k;i++)z|=(on(xs[i])!==on(xs[k+2*i%k]))<<i;return z;});
 const questions=rails.flatMap((xs,i)=>xs.length?Array.from({length:k},(_,j)=>[i,j]):[]);
 for(const [bad,bit] of [[-1,-1],...questions]){
  const A=new Set(),F=new Set();
  function hit(xs,l,r){for(let q=0;q<T;q++){A.add(xs[l]-q);F.add(xs[r]+q+1);}}
  rails.forEach((xs,i)=>{
   if(!xs.length)return;
   const v=masks[i]^(i===bad?1<<bit:0);
   for(const [l,r] of deduce[v])hit(xs,l,r);
   for(let j=L;j<xs.length;j++)if(on(xs[j]))hit(xs,j,j); // robust direct reads
  });
  if(!A.has(a)||!F.has(b))throw Error(JSON.stringify({a,b,bad,bit}));
  checks++;maxList=Math.max(maxList,A.size*F.size);
 }
}
console.log({checks,maxList});
```
