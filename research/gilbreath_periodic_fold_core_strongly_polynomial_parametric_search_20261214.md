# Select the permanent core without building the periodic fold chart

[The permanent interval theorem](https://github.com/eliottcassidy2000/math/blob/f792e8f189d433e947aa0d8c726a21d8faee0946/research/gilbreath_periodic_shared_fold_permanent_interval_20261214.md) identifies the core as Fix(F²) and uses two magnitude-dependent binary searches to locate it. [Euler's radius-band fast-forward](https://github.com/eliottcassidy2000/abstract-structures/blob/ca95120048d402e40847c77a004204abbc3596b4/cards/marked-ray-escape/gilbreath-periodic-fold-radius-band-fast-forward.md) uses a fixed center and a piecewise affine chart. The core and center can be isolated by one symbolic trace for each endpoint: **O(r²) exact arithmetic operations, independent of the magnitudes, without building the chart.**

For a word of r nonnegative integer drivers let M be the largest, F the return, G=F², and h(x)=G(x)−x on [0,M]. Since G is 1-Lipschitz, h is nonincreasing. Its zero set is the known permanent interval [L,U]. The oracle G(c) costs 2r absolute differences. Crucially it determines which way the *unknown endpoint* lies relative to any test c:

    L>c iff h(c)>0;
    U≥c iff h(c)≥0.

The strictness differs and cannot be discarded: at h(c)=0, the lower endpoint is weakly to the left, and the upper endpoint weakly to the right.

## Symbolically follow one itinerary

Start with a bracket [0,M] for the desired endpoint x and symbolic height y(x)=x. At the jth fold the current symbolic height is σx+b with σ either +1 or −1 on the retained bracket. Its comparison against driver d changes at c=σ(d−b). If c is outside the bracket its sign is already determined. Otherwise evaluate h(c), use the proper one-sided oracle above, and intersect the bracket with the resulting half-line. Follow only the signed affine branch on that half-line. A tie at the boundary is harmless, since the two fold formulas agree there. Never enumerate the other branch.

After the 2r folds, G(x)=σx+b on the closed retained bracket. If σ=−1 its unique fixed point is b/2. If σ=+1, b must be zero since the bracket contains a fixed point. The desired answer is now the left or right bracket endpoint, respectively: the entire bracket is fixed. Each endpoint uses at most 2r oracle calls and O(r) bookkeeping operations, giving O(r²) operations. With integer drivers every threshold c and intercept is integral; G preserves parity, so its reflected branch intercept is even. Bit sizes are controlled by the input magnitudes and O(log r). Taking the better of this and integer binary search gives O(r·min(r,log(M+1))) arithmetic operations apart from the degenerate M=0 case, which is immediate.

A fixed point of F is (L+U)/2, whether the core map is identity or reflection. This gives a strongly polynomial setup for the radius-band center, **not** a claim that the whole transient chart is polynomial in r. A single return really can have exponentially many affine pieces: for a word of descending powers of two, start on [0,M]; the first fold reflects the interval, and each subsequent driver at half the preceding interval width doubles the number of affine branches. The small core algorithm need not visit them.

## Validation and mathematical scope

Exact replay checks all 37,448 words of lengths one to five on drivers 0,…,7 against brute enumeration, and 2,048 more words with BigInt drivers of up to 256 bits, validating both sides of each returned core. This computes the exact eventual window including the case of two persisting same-parity states. It does not guarantee the presence of a helpful periodic block in the prime tape.

Three archive moves: the [Hilbert orthoscheme packing experiment](https://github.com/eliottcassidy2000/math/blob/91a62c4b02d1dc3cde83a11fc0dbdcba7e7ddafe/04-computation/hilbert3_at_nine.py) suggested selecting the one cell that contains the witness rather than cutting every cell; the [relative tournament boundary kernel](https://github.com/eliottcassidy2000/math/blob/17c632fd33fac3c69e9b65933c7ddad211799375/04-computation/beta2_relative_kernel.py) suggested testing the invariant after projection to a smaller frame; and the [Landau score-slack archive](https://github.com/eliottcassidy2000/math/blob/6dffffd5a4b8b9c75a34762c273d94053e8de721/04-computation/landau_deep_s189.py) suggested retaining exactly which side of equality binds. These are inspirations for the symbolic decoder, not claims that those independent invariants coincide.

```js
function F(a,x){for(const d of a)x=x>=d?x-d:d-x;return x;}
function boundary(a,M,isUpper){
 let L=0n,U=M,sgn=1n,off=0n,test=0;
 for(const d of a){
  const c=sgn*(d-off);
  let right;
  if(c<L)right=true;
  else if(c>U)right=false;
  else {
   const v=F(a,c)-c;test++;
   right=isUpper ? v>=0n : v>0n;
   if(right)L=c;else U=c;
  }
  if((sgn===1n)!==right){sgn=-sgn;off=d-off;}
  else off-=d;
 }
 if(sgn===-1n){if(off%2n)throw Error("noninteger boundary for even word");let x=off/2n;if(x<L||x>U)throw Error("outside");return [x,test];}
 if(off!==0n)throw Error("lost fixed interval");return [isUpper?U:L,test];
}
function core(a){
 const M=a.reduce((m,x)=>x>m?x:m,0n),b=a.concat(a);
 return [boundary(b,M,false),boundary(b,M,true)];
}
function br(a){
 const M=Number(a.reduce((m,x)=>x>m?x:m,0n)),W=[];
 for(let i=0;i<=M;i++){let z=BigInt(i);if(F(a,F(a,z))===z)W.push(z);}
 return [W[0],W.at(-1)];
}
let small=0,large=0,max=0;
for(let r=1;r<=5;r++)for(let z=0;z<8**r;z++){
 let a=[],k=z;for(let i=0;i<r;i++){a.push(BigInt(k%8));k=Math.floor(k/8);}
 let [[L,l],[U,u]]=core(a),[x,y]=br(a);if(L!==x||U!==y)throw Error("small");
 max=Math.max(max,l+u);small++;
}
let seed=739;const rand=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let i=0;i<2048;i++){
 const r=1+rand()%24,a=Array.from({length:r},()=>{let x=0n;for(let j=0;j<8;j++)x=(x<<32n)+BigInt(rand());return x;});
 const [[L,l],[U,u]]=core(a),M=a.reduce((m,x)=>x>m?x:m),g=x=>F(a,F(a,x))-x;
 if(L>U||g(L)||g(U)||L>0n&&g(L-1n)<=0n||U<M&&g(U+1n)>=0n)throw Error("large");
 if(l+u>4*r)throw Error("comparison budget");large++;
}
if(small!==37448||large!==2048)throw Error('census');console.log({small,large,max});
```
