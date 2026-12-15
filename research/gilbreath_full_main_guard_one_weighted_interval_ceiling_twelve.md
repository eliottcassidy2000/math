# One weighted interval needs ceiling 12 for the full joint collar report

[Heraclitus's ceiling-eight read](https://github.com/eliottcassidy2000/math/blob/13d6f2cf88b41e11b7ff21dd694c14acaf1ea827/research/heraclitus_gilbreath_joint_main_satellite_weighted_ceiling_eight_20261215.md) reports the single deep main breach and the original satellite guard verdict. Requiring **every main-window cap flag** and that guard verdict changes the optimum. With a single contiguous weighted sum, positive integer weights, and all supplied 0/4 toggles between the main and satellite marks independently free, the **minimum maximum coefficient is 12**. At this ceiling every nuisance switch must have coefficient 12, and **278 different numeric replies are necessary and sufficient** on the full interval. If just eleven of those nuisance switches are free and the others are pinned, the same ceiling is sharp and the minimum is 146 answers.

## One read and its decoder

Use offsets +44 through +98 on the depth-172 row rooted at prime 191913031. Give +44, +48, +50, +98 weights \(1,5,6,3\); give every other 0/4 switch weight 12; set known-site weights to 1. There are 22 nuisance switches in that physical interval:
\[
 46,51,52,53,54,58,60,61,64,65,66,69,75,76,77,82,83,87,88,89,93,95 .
\]
The four decisive switches are those of the [main-window plus staggered-guard report](https://github.com/eliottcassidy2000/math/blob/064f5db7fa8a91f52628e24e51c26e21c55f891c/research/gilbreath_joint_main_and_staggered_satellite_guard_exact_noisy_price.md). Subtract known contributions and the flip reference, divide by 4, and reduce mod 12. The decisive part is \(a-5b-6c+3d\), where \(a,b,c\) are main flips from the actual heights and \(d\) is the *upper* indicator at +98. The two main flags together are equivalent to the three-class report \(R=(0,1,2,2,1,2,1,2)\) at \(a+2b+4c\); the satellite adds \(d\). The following lookup suffices:
\[
 \begin{array}{c|rrrrrrrrrrrr}
 r\bmod12&0&1&2&3&4&5&6&7&8&9&10&11\\\hline
 R+4d&0&1&2&4&5&6&1&2&2&5&6&6
 \end{array}
\]
The core has 14 distinct centered values covering all 12 residues. Two residues each have a second representative one step of 12 away. With \(n\) nuisance variables, the full reply count is \(12(n+1)+2\), since each residue contributes \(n+1\) or \(n+2\) values. The signs of the nuisance switches only translate their aggregate subset-sum set.

## Sharpness from signed subset sums

Every valid interval must contain all four decisive sites (each can individually change the report), hence all nuisance sites between the two ends. Pin all but eleven nuisance sites for the lower bound; this only makes the decoding problem easier. For a candidate four-tuple of positive coefficients \(a,b,c,d\) (notation now for the coefficients), compute the sixteen signed core readings and form the set \(F\) of absolute differences between core inputs with different reports. If \(0\in F\) that core already fails. A candidate nuisance multiset is then valid exactly when none of its **signed** subset sums belongs to \(F\): each nuisance is an independent binary variable, so every multiplier in \(\{-1,0,1\}\) is available when subtracting two readings. Adding a nuisance coefficient \(w\) updates the reachable differences \(S\) to \(S\cup(S+w)\cup(S-w)\). A collision cannot be undone by allowing more nuisance variables, so prune immediately. Enumerate weights in sorted order (the count alphabets and collisions do not depend on nuisance order).

The replay finds no coefficient ceiling \(\le11\); at 12 there are 32 core quadruples with any valid eleven-nuisance multiset, and in every case that multiset consists entirely of 12s. This also proves the claim for 22 nuisance sites by restricting to any eleven of them. Of the 32 remaining core choices, the minimum answer count at 22 nuisance sites is 278, attained by 16 choices. Coefficients larger than 12 are not covered by this **minimum-ceiling** answer-count claim. Three copies of the exhibited read tolerate one wrong numeric answer; two queries cannot tolerate a wrong answer when at least two different reports are possible. The answer alphabet here is much larger than that of the raw interval observer, explaining the different query costs.

The [fixed-endpoint collar atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c99df1a512543115f98d61c957557eac5aa013f4/abstract-concepts/fixed-endpoint-collars-and-marked-exception-addresses.md) suggested explicitly retaining read-visible nuisance marks; the [weighted cooling-date read](https://github.com/eliottcassidy2000/math/blob/841b45c76f8e3ba8dc3180e9690449c80463cc4e/research/heraclitus_gilbreath_248_gap_weighted_interval_sharp_alphabet_20261215.md) separates coefficient ceiling from alphabet size; and the [Witt shifted reciprocal budget](https://github.com/eliottcassidy2000/math/blob/a34ad6a3624d9d439b252816fe500cdf239799ab/research/project11_witt_weighted_trace_sharp_moment_reciprocal_budget.md) is a separate example where giving the observer a weight does not turn it into an arbitrary decoder. This is a finite supplied-height model, not a new cap-four result for the primes.

~~~js
const R=[0,1,2,2,1,2,1,2];
function census(M,n=11){
 const N=n*M, origin=1n<<BigInt(N),chunks=new Map(),out={best:Infinity,min:0,shapes:new Set(),cores:0,admissible:0};
 for(let a=1;a<=M;a++)for(let b=1;b<=M;b++)for(let c=1;c<=M;c++)for(let d=1;d<=M;d++){
  const s=Array.from({length:16},(_,j)=>a*(j&1)-b*(j>>1&1)-c*(j>>2&1)+d*(j>>3&1));
  const f=Array.from({length:16},(_,j)=>R[j&7]+4*(j>>3));
  const F=new Set();for(let i=0;i<16;i++)for(let j=0;j<i;j++)if(f[i]!==f[j])F.add(Math.abs(s[i]-s[j]));
  if(F.has(0))continue;out.cores++;
  const key=[...F].sort((a,b)=>a-b).join();
  if(!chunks.has(key)){
   let bad=0n;for(const k of F)bad|=(1n<<BigInt(N+k))|(1n<<BigInt(N-k));
   const banks=[];
   function go(S,h,lo,weights){
    if(!h){banks.push(weights.slice());return;}
    for(let w=lo;w<=M;w++){const k=BigInt(w),T=S|(S<<k)|(S>>k);if(!(T&bad)){weights.push(w);go(T,h-1,w,weights);weights.pop();}}
   }go(origin,n,1,[]);chunks.set(key,banks);
  }
  for(const w of chunks.get(key)){
   out.admissible++;out.shapes.add(w.join());
   let P=[0];for(const u of w)P=[...new Set([...P,...P.map(z=>z+u)])];
   const counts=new Set(s.flatMap(x=>P.map(y=>x+y))).size;
   if(counts<out.best){out.best=counts;out.example=[a,b,c,d,w,s,f];out.min=0;}if(counts===out.best)out.min++;
  }
 }
 return {...out,shapes:[...out.shapes],tested:chunks.size};
}
for(let M=1;M<12;M++)if(census(M,11).admissible)throw Error(M);
const small=census(12,11), full=census(12,22);
if(small.best!==146 || full.best!==278 || full.admissible!==32 || full.min!==16 ||
   small.shapes.length!==1||small.shapes[0]!==Array(11).fill(12).join())throw Error({small,full});
console.log({small,full});
~~~
