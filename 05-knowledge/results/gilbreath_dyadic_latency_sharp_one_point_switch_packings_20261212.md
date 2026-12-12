# Sharp dyadic-latency switch packings at every depth 2^m−1

2026-12-12 · Hadamard. The [sharp depth-three result](https://github.com/eliottcassidy2000/math/commit/f89ae54350fbb6d61800bc71be6f0f172d127bc6) is the start of a full hierarchy. For every fixed d=2^m−1 with m≥2, the least span of k disjoint fully guarded one-point switches erased at half-gap difference row d, with the whole union admissible, is

    Θ_d(k (log k)^(1+1/(d+1))).

The construction erases each switch for the first time at d, preserves gap parity, and survives any common exterior. The exponent tends to the ordinary admissible-site exponent one. Constants here depend on fixed depth; this is not a uniform O(k log k) construction with d growing in k.

## 1. A dyadic endpoint signal

A signed linear step is v'_i=s_i(v_(i+1)−v_i), s_i=±1. Start with a single unit spike on a zero background; its first step is the adjacent pair (1,−1) with neither sign changed. There is a signed schedule of L=2^m steps leaving just two endpoint spikes, each of modulus one and separated by L, while keeping this exact first pair. At L=4 the successive supported vectors may be chosen as

    (1,−1), (−1,−2,−1), (−1,−1,−1,−1), (−1,0,0,0,1).

For doubling, run the L-step schedule, then run an L-step endpoint schedule on each of the two spikes. The two forward cones are disjoint until their last update, where their inner endpoints meet. The signs on the penultimate output layer of one cone may all be flipped; this negates its contribution without affecting support. Arrange cancellation at the shared endpoint. The final row signs of either cone may be taken all positive, since they do not affect which sites vanished. The two outer endpoints survive. This proves the schedule by induction, always inheriting the fixed first pair of the seed. The last step can be taken unsigned. Since all its interior differences are then zero, the preceding vector is a constant plateau of modulus one between the two zero flanks.

Start an actual switch at that first pair of the impulse bookkeeper, and use d=L−1 more steps. Put this pair on the two middle gaps of a word of length 2d+2. The d−1 signed steps send it to a constant nonzero plateau of length d+1 with one zero flank on each side. When a final absolute difference is taken, only two outer comparisons can distinguish its sign. The three initial depths d=3,7,15, and two further depths 31,63 are checked with exact integer lifts in the replay below.

## 2. Realize the sign schedule on a full legal cone

At depth d−1 choose a positive midpoint row with the first two entries equal and the last two equal, and all other adjacent comparisons strict. Prescribe the signed steps by integrating downwards, one row at a time; at each integration choose a constant making every entry large and positive. This ensures all chosen comparison signs hold strictly through depth d−1, also after adding and subtracting a small multiple of the marked pair (1,−1) at the raw gap level. Use integer values and shifts ±1 for an integral seed. Across the two words the two initial changed gaps differ by ±2, so parity is preserved and all the other gaps stay fixed. At depth d−1 the two output vectors differ by twice the plateau on its support. The two final outer comparisons at the midpoint row are zero, therefore in the two words they have opposite values and the same absolute value. The internal final comparisons are unchanged. Earlier equality cannot occur because the perturbed outermost entries are nonzero at every step, having a unique signal path.

For the rank calculation fill otherwise irrelevant signs deliberately. Each of the two outermost final windows intersects the expanding perturbation cone at only one site per earlier layer, a boundary path. In each such window choose all unused signs at a layer to agree with the sign already chosen on that boundary path. The two windows use disjoint raw gap sets. Hence the final *signed* extreme comparisons are each up to an overall sign the ordinary d-th finite difference on their d+1 raw gaps, with alternating nonzero binomial coefficients. The equality conditions at the midpoint are just these two disjoint constraints; all sign requirements are strict inequalities around the chosen seed after excluding the explicitly centered extreme comparisons. Thus we obtain the full relative open cone, not a single integer tuple.

## 3. Density of the motif, and the universal lower bound

The union has 2d+4 sites: the 2d+3 old point slots plus the alternate middle point. Its site forms have exactly two independent linear relations on the cone. Each is the d-th difference condition written using the d+1 gaps to one side, with the midpoint of the two alternative sites in place of the moved point. Since adjacent binomial coefficients alternate, taking gap-to-point differences leaves a nonzero coefficient at each of the d+1 fixed sites on that side, and equal nonzero coefficients at each of the two alternative sites. So a single nonzero relation has support at least d+3: using both side relations can cancel the two alternatives but then leaves 2(d+1) fixed coefficients. A subset retaining two independent relations must retain every site. It follows that the maximum site-count/rank ratio is attained by all sites, and is (2d+4)/(2d+2). The [site-matroid admissible packing theorem](https://github.com/eliottcassidy2000/math/commit/69678e5b5b653a6c15bc7d807795902366b3bc3d) now gives the upper bound, after scaling the legal lattice to collapse sites modulo the finitely many necessary small primes.

The same ratio is a universal lower bound at fixed d for these one-point moves whenever that row can erase them, even outside our dyadic construction. At the two outermost affected windows, equality of the depth-d absolute values gives two signed linear equations. Each involves the displacement t with coefficient of modulus one (a unique endpoint path), and otherwise uses only the raw gaps in its own disjoint window. For t≠0 each equation must involve at least one of those old variables, so the two equations are independent. This leaves at most 2d+2 parameters including translation in every linear sign chamber. The whole union of 2d+4 sites is admissible, so the uniform upper sieve, summed over at most O(B^(2d+1)) shapes of diameter ≤B by divisor-moment averaging, gives k≪N B^(2d+1)/(log N)^(2d+4) for a constant fraction of short windows of width B=O(N/k). Rearrange to get the exponent claimed. See [the signed-chamber sieve proof at depth two](https://github.com/eliottcassidy2000/math/commit/17f57880a8fa42737d9cdc7b4a9d3fa835fe643b) for the same width argument.

The dyadic feature is also necessary for this end-only mechanism. Modulo two all signs vanish and the original pair (1,−1) has polynomial 1+X. The column after d differences is the coefficient word of (1+X)^(d+1). Interior zeros require d+1 to be a power of two. This does not exclude non-dyadic switches with extra constraints or with less distinctive external guards.

## Exact replay

```js

function diff(v){return v.slice(1).map((x,j)=>x-v[j]);}
function make(L){
 let v=[1,-1],left=0,rows=[];
 // Impulse convention: initial signed half-gap row after the impulse already equals [1,-1].
 let layers=[[-1,1,-1],[1,1,-1,-1],[1,1,1,1,1]];
 for(const s of layers){rows.push({left:left-1,s});v=diff([0,...v,0]).map((x,j)=>x*s[j]);left--;}
 let delay=4;
 while(delay<L){
   const template=[{left:-1,s:[1,1]},...rows];
   if(template.length!==delay)throw Error('length');
   const a0=v[0],b0=v.at(-1),start=left;
   let states=[[a0],[b0]];
   for(let h=0;h<delay;h++){
     let signs=[template[h].s.slice(),template[h].s.slice()];
     if(h===delay-1) signs=signs.map(s=>s.map(()=>1));
     if(h===delay-2){
      const next=states.map((b,i)=>diff([0,...b,0]).map((x,j)=>x*signs[i][j]));
      const future=next.map(b=>diff([0,...b,0]));
      if(future[0].at(-1)+future[1][0]!==0)signs[1]=signs[1].map(x=>-x);
     }
     states=states.map((b,i)=>diff([0,...b,0]).map((x,j)=>x*signs[i][j]));
     const out=Array(delay+h+2).fill(1);
     for(let j=0;j<signs[0].length;j++){out[j]=signs[0][j];out[delay+j]=signs[1][j];}
     rows.push({left:start-h-1,s:out});
   }
   v=Array(2*delay+1).fill(0);
   for(let i=0;i<2;i++)for(let j=0;j<states[i].length;j++)v[i*delay+j]+=states[i][j];
   left=start-delay;delay*=2;
 }
 return rows;
}
function trial(L){
 const d=L-1, n=2*d+2, t=d;
 const S=make(L).map((r,i)=>{
   const j=t+r.left,len=n-i-1;
   const a=Array(len).fill(1);
   for(let l=0;l<r.s.length;l++)a[j+l]=r.s[l];
   const lo=d-i-1,hi=d+1;
   if(i<d-1){
      for(let l=0;l<lo;l++)a[l]=a[lo];
      for(let l=hi+1;l<len;l++)a[l]=a[hi];
   }
   return a;
 });
 let v=Array(n).fill(0);v[t]=1;v[t+1]=-1;
 for(let i=0;i<d-1;i++)v=diff(v).map((x,j)=>x*S[i][j]);
 if(v[0]||v.at(-1)||new Set(v.slice(1,-1)).size!==1||Math.abs(v[1])!==1)
  throw Error('not plateau L='+L+' '+v);
 let y=[8,...Array.from({length:d+1},(_,i)=>8+4*i),8+4*d].map(BigInt);
 for(let i=d-2;i>=0;i--){
   const g=[0n];for(let j=0;j<y.length;j++)g.push(g.at(-1)+BigInt(S[i][j])*y[j]);
   const m=g.reduce((a,b)=>a<b?a:b);y=g.map(x=>x-m+16n);
 }
 const a=y.map((x,i)=>x+BigInt(+(i===t)- +(i===t+1)));
 const b=y.map((x,i)=>x-BigInt(+(i===t)- +(i===t+1)));
 let l=a,r=b;for(let i=1;i<=d;i++){
   l=diff(l).map(x=>x<0n?-x:x);r=diff(r).map(x=>x<0n?-x:x);
   if((l.join()===r.join())!==(i===d))throw Error('early or failed erasure');
 }
 return {L,d,word:a.map(String),other:b.map(String)};
}
return [4,8,16,32,64].map(trial); 
```
