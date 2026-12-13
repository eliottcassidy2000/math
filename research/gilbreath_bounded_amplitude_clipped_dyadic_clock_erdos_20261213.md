# The clipped-dyadic clock for bounded Gilbreath drivers

**PROVED** for abstract folds. No claim that a prime diagonal supplies the word.

Take t folds x↦|x−c| with 0≤c≤D on [0,L]. Require the whole image in [0,H] and terminal height zero for the upper entrance L. The maximum possible L is
```
M_t = Σ(j=0,…,t−1) min(D, 2^j H).
```
For H,D>0 the unique maximizer uses these clipped dyadic letters in descending order. This adds a maximum driver to the [unrestricted marked clock](https://github.com/eliottcassidy2000/math/blob/569fbccf2853e5676dbb147d1c212d3da5b9e3e8/research/shannon_gilbreath_exact_endpoint_zero_uniform_cap_clock_20261213.md). Unlike the [two-amplitude warmup](https://github.com/eliottcassidy2000/abstract-structures/blob/4c9fc1499cf8cdd1501220790fad2468e86dcddd/abstract-concepts/gilbreath-two-amplitude-arbitrary-cap-and-optimal-warmups.md), it constrains the largest driver, not the support.

**Upper bound.** If the first c≤L, the folded interval contains [0,L−c] with marked upper entrance L−c (even if it is not the maximum of the larger image). Thus L−c≤M_(t−1). If c>L then L≤D. Independently the one-mark variation bound is (2^t−1)H: the pre-last line has 2^(t−1) pieces at most in [c−H,c+H], and the final piece ends at c and contributes at most H rather than 2H. Thus M_t≤min(D+M_(t−1),(2^t−1)H). Starting at M_0=0, this is exactly the stated bound.

**Construction.** Let q be the number of unclipped letters and M=(2^q−1)H. The ordinary descending q-letter dyadic word maps [0,M+H] into [0,H] and sends M to zero. Its range claim follows from halving an interval at each step; the mark sees only subtraction. For q=0 the empty word is the identity. If clipping occurs, D<M+H. Prepend a D; it sends the mark M+D to M and takes [0,M+D] into [0,max(D,M)], inside the wider dyadic range. Each subsequent prepended D increases the admissible interval by D and preserves the selected upper-end itinerary.

**Rigidity.** In a strictly clipped step the extremal length is D+M_(t−1). A first driver below D leaves a marked value larger than the remaining bound. Strip the forced D, using the subinterval [0,L−D]. At an unclipped extremum, saturation of variation forces every pre-last fold to double all its pieces. With at least two folds, the pre-last line starts decreasing, ends increasing, and has an interior zero at a fold crease. Its interior extrema saturate c−H or c+H, so the last driver c is H; the pre-last cap is 2H and its marks at the left and right are 2H and H. The [two-mark rigidity theorem](https://github.com/eliottcassidy2000/math/blob/f45ad0518b1d40edd9b913946f5d0b7e4a53f011/research/gilbreath_prescribed_endpoint_sharp_span_erdos_20261213.md) forces the remaining descending dyadic word. With just one fold the zero mark fixes its driver. The case D=2^(t−1)H belongs to the unclipped regime.

**Even input shelf.** For integer H,D and {0,2,…,L}, let K=2 floor(H/2)+1. The exact maximum is the greatest even integer ≤M_t(K,D). The output parity is even because the upper mark goes to zero, and 1-Lipschitz interpolation bounds the entire real window by K. Conversely use the integer word at cap K. If its span is odd, take the rightmost M_t−1 units and shift the left end back to zero by subtracting one from the first positive driver. The upper mark and all caps are preserved, and the even shelf outputs round down from K to H. No uniqueness is claimed after this rounding.

Example: with H=2, D=3 and four folds, the real maximum is 11 via (3,3,3,2). On the even shelf it is 12 via (3,3,3,3). The clock is exponential only until it hits the driver ceiling, then linear with slope D.

## Exact replay

```js
function F(x,w){for(const c of w)x=Math.abs(x-c);return x}
function* words(t,D,w=[]){if(!t){yield w;return}for(let c=0;c<=D;c++)yield* words(t-1,D,[...w,c])}
let n=0
for(let D=1;D<=5;D++)for(let H=1;H<=4;H++)for(let t=1;t<=5;t++){
 const w=Array.from({length:t},(_,i)=>Math.min(D,2**(t-1-i)*H))
 const M=w.reduce((a,b)=>a+b,0)
 let max=-1,atMax=[]
 for(const v of words(t,D)){
   for(let L=0;L<=t*D;L++)if(F(L,v)===0&&Array.from({length:L+1},(_,x)=>F(x,v)).every(y=>y<=H)){
     if(L>max){max=L;atMax=[]}
     if(L===max)atMax.push(v)
   }
 }
 if(max!==M||atMax.length!==1||atMax[0].join()!==w.join())throw Error('maximum or uniqueness')
 n++
}
console.log({n})
```
