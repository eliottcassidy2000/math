# Exact finite-collar output histograms have a sharp linear description

For w nonnegative integer companions in wall-to-exterior order, let F be the reverse-order absolute-difference fold. On the natural interior input interval **[0,S]**, where S is the companion sum, the output-height histogram is a step function with at most **2w+1 jumps**, including the jump at height zero. This is sharp for every w≥2. It gives all finite-threshold counts at once, even when the actual safe inputs for one threshold form exponentially many intervals. This counts all inputs in a specified range; it is not a claim about their distribution on prime gaps.

## Forward height counts are the dual of the inverse rank recurrence

Let H_i(b) be the formal sum of point masses at F_i(x) for 0≤x≤b, where F_i uses the first i companions. H_i(b)=0 for b<0. The existing [inverse rank summary](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-collar-permanent-holes-and-quadratic-size-rank-summary.md) was at one safety threshold. Before evaluating a threshold, reflection and translation give exactly the same recurrence **as a measure identity**:
```
 b<c_i: H_i(b)=H_(i−1)(c_i) − H_(i−1)(c_i−b−1).
 b≥c_i: H_i(b)=H_(i−1)(c_i) + H_(i−1)(b−c_i) − H_(i−1)(0).
```
Each existing prefix endpoint contributes one moving endpoint, and across a whole level the only new shared endpoints are 0 and c_i. After expanding w levels and coalescing equal arguments, at most 2w+1 signed base intervals H_0(b)=[0,b] remain. Their left end is common. The moving endpoint mapping is, for each fixed c, injective on each branch but not across branches; coalescing correctly accumulates the signed multiplicities.

The base expansion alone gives a linear-size description (at most 2w+2 jump sites including the common start). The following direct walk argument sharpens it on the natural interior interval.

## Sharp endpoint accounting

Instead of counting the common height-zero start separately, use elementary integer **runs** between successive revision points of the map x↦F(x) on 0,…,B. Each step changes F by ±1. A non-endpoint turn at height h contributes either +1 at h and +1 at h+1 (a minimum), or −1 at h and −1 at h+1 (a maximum), to the first difference of the height histogram. This follows by adding the two incident runs and counting the turning vertex only once. The two endpoints each contribute one possible jump, depending on the direction of the adjacent step. All turns of a given value share these two potential jump sites. A priori this gives 2w+2. The improvement by one uses the *outermost fold*: its potential turn value is F_(w−1)(0), which equals F(0) when c_w=0; in general F(0) need not be one of these values, so the sharp unconditional bound for **arbitrary B** is **2w+2**. For the natural interior interval **B=S=sum c_i**, the right endpoint value is zero, and it shares the jump at zero with the last inner turn value F_0(0)=0. Its adjacent step is decreasing, so its contribution is at zero. Hence the bound on **[0,S]** is **2w+1**. Degenerate zero-width inputs give a singleton measure directly.

For sharpness on [0,S], choose increasing deficits δ_i=3i and set c_i=previous total+δ_i. Since the left copy extends beyond the old right endpoint, the histogram updates as
```
 H_i(S_i)=2H_(i−1)(S_(i−1)) + 1_[1,δ_i] − atom(δ_(i−1)),  δ_0=0.
```
The jump at zero, the jump at one, two jumps at each earlier positive δ_i and δ_i+1, and the final jump δ_w+1 are all nonzero for w≥2. This supplies exactly 2w+1 jump sites.

## Wheel reads and replay

The same arithmetic works for inputs x congruent to r modulo m. Reflection changes r to c_i−r, translation to r−c_i, and the seam correction is included only if c_i itself lies in the class. Coalesce by (prefix endpoint, residue); there are at most O(wm) such pairs at a level. Each base interval is now one finite residue progression. This gives an O(w²m) arithmetic procedure for the histogram restricted to a wheel class, not a primality or consecutiveness test. Without a residue restriction use m=1, O(w²) arithmetic operations and O(w) rolling working size. Prefix sums of the sorted jumps answer height-threshold count queries by binary search with a final partial interval. This complements [last-hole tomography](https://github.com/eliottcassidy2000/math/blob/8acbbcc74f0d521e5c052ea9d6fb307349c1f3b9/research/gilbreath-collar-all-thresholds-prefix-record-tomography.md), which preserves input position rather than output multiplicity.

```js
function bins(c,hi,lo=0n,mod=1n,r=0n){
 c=c.map(BigInt);hi=BigInt(hi);lo=BigInt(lo);mod=BigInt(mod);r=BigInt(r);
 const res=x=>(x%mod+mod)%mod;
 let P=new Map();
 const add=(M,b,q,w)=>{if(b<0n||!w)return;q=res(q);if(q>b)return;let key=b+","+q;const a=M.get(key);M.set(key,[b,q,w+(a?.[2]??0n)]);};
 add(P,hi,r,1n);add(P,lo-1n,r,-1n);
 for(let i=c.length-1;i>=0;i--){
   const t=c[i],Q=new Map();
   for(const [b,q,w] of P.values()){
    if(!w)continue;
    add(Q,t,t-q,w);
    if(b<t)add(Q,t-b-1n,t-q,-w);
    else{add(Q,b-t,q-t,w);if(q===t%mod)add(Q,0n,0n,-w);}
   }
   P=Q;
 }
 const H=new Map();const point=(x,q,w)=>{let key=x+","+q;const a=H.get(key);H.set(key,[x,q,w+(a?.[2]??0n)]);};
 for(const [b,q,w] of P.values())if(w){point(q,q,w);point(q+mod*((b-q)/mod+1n),q,-w);}
 return [...H.values()].filter(x=>x[2]!==0n).sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0);
}
function fold(c,x){for(let i=c.length-1;i>=0;i--){x-=BigInt(c[i]);if(x<0n)x=-x;}return x;}
function val(A,h,m){return A.reduce((s,[x,r,w])=>s+(x<=h&&h%m===r?w:0n),0n);}

let total=0;
for(let w=1;w<=5;w++)for(let mask=0;mask<4**w;mask++){
 const c=Array.from({length:w},(_,i)=>mask>>(2*i)&3),S=c.reduce((a,b)=>a+b,0);
 for(let mn=1;mn<=5;mn++){let m=BigInt(mn);for(let rn=0;rn<mn;rn++){
   let r=BigInt(rn),lo=BigInt(mask%3),hi=BigInt(S+mask%5);
   const A=bins(c,hi,lo,m,r),cat=Array(S+6).fill(0n);
   for(let x=lo;x<=hi;x++)if(x%m===r)cat[Number(fold(c,x))]++;
   if(cat.some((n,h)=>n!==val(A,BigInt(h),m)))throw Error("histogram");
   total++;
 }}
}
if(total!==20460)throw Error("test count");
for(let w=2;w<=12;w++){let c=[],S=0n;
 for(let i=1;i<=w;i++){let x=S+BigInt(3*i);c.push(x);S+=x;}
 if(bins(c,S).length!==2*w+1)throw Error("sharpness");
}
```
