# Rule 90's entire wide boundary is a train of dyadic deficit restarts

For the public singleton Rule 90, let C(k,T) count distinct width-k moving words seen through row T, and let W(k,T) be its affine continuation from wide widths. Let P be the largest power of two at most T, with T≥2; put L=2P−T and d=4P−k. For every k≥2T the exact shortfall is

    W(k,T)−C(k,T) = Σ_{A dyadic, L≤A≤P/2} H(A−L,d),
    H(h,d) = Σ_{s=0}^h max(d−2s,0).

In the early half the sum is empty, and it is also zero for k≥4P. In particular the wide Rule 90/150 cancellation error in the late half has this formula, not just the last two columns: Rule 150 is already affine at all the widths k≥2T≥3P where the Rule 90 error is nonzero.

At a fixed width within this range the **row birth shortfall** is a sum of exact descending ramps: every dyadic A≤P/2 starts a new ramp at row 2P−A, of height d, then d−2, d−4, … . The width restriction matters: the formula is not asserted once k<2T. At the midpoint it gives exactly the same capped staircase shape as [the Rule 150 midpoint restart](https://github.com/eliottcassidy2000/abstract-structures/blob/6428eeba56c98dc1377c997c978a0e41ac34414f/abstract-concepts/rule150-two-stage-deficit-near-affine-cutoff.md), but the onset widths and later pulses differ.

## At most one active ramp, and a constant-size evaluator

After the [logarithmic evaluator](https://github.com/eliottcassidy2000/math/blob/c3e9ebaae28d0fa4d086d0afe8ea8c8b4f9923ef/research/hardy-rule90-entire-affine-deficit-logarithmic-evaluator.md), the formula simplifies further. If d>0, let A₀ be the least power of two ≥L and n=ceil(d/2). When A₀≤P/2, put m=min(n,A₀−L+1) and c=log₂(P/(2A₀)). Then the deficit is

    m(d−m+1) + c n(d−n+1).

If A₀>P/2 or d≤0 the deficit is zero. All dyadic A>A₀ are at least 2L, and n≤L in this width range, so every other eligible staircase is already complete. This uses only bit lengths and a fixed number of arithmetic operations. Likewise, a nonzero birth ramp requires L≤A<L+d/2≤2L, and there is at most one power of two in that half-open interval. Thus the birth shortfall never adds two positive ramps in the wide band.

## Proof

Use [Hardy's prefix/suffix reduction](https://github.com/eliottcassidy2000/math/blob/0a1278c3b6eff163298748e0efa447bc7b92187b/research/hardy-rule90-affine-cutoff-sharp-second-half-dyadic.md). For k≥2T only two-sided, nonfull cores contribute. A core with largest half-lattice position h=Q+j and prefix/suffix next gaps r,l contributes max(2(h+r+l)−k,0), where Q is dyadic and j<Q. For Q<P the threshold is at most 4Q≤2P, so only Q=P can matter.

Here is a parameterization giving both the full threshold profile and its wide simplification. In a forward prefix the low block is the submask set of v<P, and the low digit j of its last mark is a submask of v. Write u=j+r for the next submask of v. If A is the bit flipped from zero to one, then the low bits of j below A are all the low bits of v, and u clears them. Hence r=A−s with s=v mod A. In the reverse prefix the low mask w is P−r, by reflecting the first mark above j into the highest mark below P. Thus w=P−A+s has every bit at or above A below P set. Reversing the roles gives the analogous description of v, with flipped bit B. If A≤B, v and w agree below B by that reverse description, and both have all bits set at B and above. Therefore v=w; the shared next gap forces A=B. This proves the palindrome property in [the ruler classification](https://github.com/eliottcassidy2000/abstract-structures/blob/e5be6dd91532cc81ff0608bcd251eb804ebaf54e/abstract-concepts/rule90-two-sided-clipped-core-ruler-classification.md) by tracking the carry that leaves the core.

Now v=P−A+s and j=qA+s where q is even and 0≤q≤P/A−2. This even condition makes A the first flipped bit; omitting it double-counts certain progressions. Conversely a prefix with these data consists of consecutive identical submask(s) blocks of span A and is palindromic, with both omitted gaps A−s. Its earliest host is T=2P−A+s, and it has between P/A+1 and 2P/A−1 blocks, so cannot be a full row: the number of occupied positions is not a power of two. There is no ambiguity in the parameters, because the core fixes P, j and v, and hence the next step fixes A.

Set m=P/A−q−2. Then m is even, and the threshold is

    2(h+r+l) = 4P−2(mA+s).

Eligibility gives A−s≥L, and k≥2T gives d≤2L. Every m≥2 contributes zero. The remaining m=0 cores contribute exactly (d−2s)₊ for 0≤s≤A−L. Subtracting consecutive T values yields the announced birth ramps. The first row in a dyadic block has no positive deficit at these widths, so no special initial term is needed.

This uses the [Rule 90/150 wide cancellation](https://github.com/eliottcassidy2000/abstract-structures/blob/5108cba88dcbed5c96f9d55a3d1f8e0835c93083/abstract-concepts/rule90-rule150-dyadic-inventory-comparison.md#an-exact-finite-identity-before-scaling) and the archive's [carrier/observer distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md): two observations of the same clipped core have to be identified before counting. This is a public singleton Rule 90 result; it does not establish anything about the stationary Rule 30 center or the prime-input Gilbreath wall.

## Exact replay: 52,032 threshold and boundary checks

~~~js
console.log((function(){
function boundary(T){
 const info=new Map();let row=1n,D=2*T+1;
 for(let t=0;t<=T;t++){
  const inds=[];for(let i=0;i<=2*t;i++)if(row>>BigInt(i)&1n)inds.push(i);
  const get=(x,w)=>{let z=info.get(x);if(!z){z={x,w,L:-1,R:-1,full:false};info.set(x,z);}return z;};
  get(row,2*t+1).full=true;
  for(let i=1;i<inds.length;i++){
    const x=row>>BigInt(inds[i]);get(x,2*t-inds[i]+1).L=Math.max(get(x,2*t-inds[i]+1).L,inds[i]-inds[i-1]-1);
    const j=inds.length-i-1,y=row&((1n<<BigInt(inds[j]+1))-1n);
    get(y,inds[j]+1).R=Math.max(get(y,inds[j]+1).R,inds[j+1]-inds[j]-1);
  }
  row=(row<<2n)^row;
 }
 let A=0,I=1,max=0,who=[];
 for(const z of info.values())if(z.full){A++;I+=1-z.w;}else{
 I+=z.L+z.R+2;
 const cut=z.w+z.L+z.R+1;if(cut>max){max=cut;who=[];}
 if(cut===max)who.push(z);
 }
 return {T,D,A,I,max,who:who.slice(0,5).map(z=>({...z,x:z.x.toString(2)})),num:info.size,profiles:[...info.values()]};
}



let count=0;
for(let T=2;T<=160;T++){
 const z=boundary(T),P=2**Math.floor(Math.log2(T)),hist=Array(4*P+1).fill(0);
 for(let Q=2;Q<=P;Q*=2)
   for(let A=1;A<Q;A*=2)
    for(let s=0;s<A&&2*Q-A+s<=T;s++)
     for(let m=0;m<=Q/A-2;m+=2)hist[4*Q-2*(m*A+s)]++;
 const got=Array(4*P+1).fill(0);
 for(const q of z.profiles)if(!q.full&&q.L>=0&&q.R>=0){
   const w=q.w+q.L+q.R+1;got[w]++;
   if(q.L!==q.R||q.x.toString(2)!==[...q.x.toString(2)].reverse().join(""))throw Error("asymmetry "+T);
 }
 for(let k=2*T;k<=4*P;k++) {let d=4*P-k,L=2*P-T,D=0; for(let A=P/2;A>=L;A/=2)for(let s=0;s<=A-L&&2*s<d;s++)D+=d-2*s;let R=0;for(let w=k+1;w<got.length;w++)R+=(w-k)*got[w];if(D!==R)throw Error([T,k,D,R]);count++;}
 for(let w=0;w<got.length;w++){if(got[w]!==hist[w])throw Error([T,w,got[w],hist[w]]);count++;}
}
return count;

})());
~~~
