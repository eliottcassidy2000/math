# Exact raw wall-probe saturation and a replicated comparison construction

Start with [Lagrange's two/three-contact density](https://github.com/eliottcassidy2000/math/commit/d813088267dd7011ade25dd1084348092227c4ed), [Parmenides's all-width marked K4 inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/37d2053dff357de76e1c29bc5491c8eb5ec07354/abstract-concepts/gilbreath-four-vertex-all-width-contact-inverse.md), and [Hardy's pair-comparison interface](https://github.com/eliottcassidy2000/math/commit/3ab349860591deccf828b1f05d22ea6176cbd3fa). Ramanujan suggested testing a single omitted flag in the seminar. This proves the exact threshold, and then changes the read operation so the saving is still possible above threshold.

Use the cap-two parity-zero transfer with n eligible arrivals. Starting at the first among these times, x is the delayed contact vector and y the wall flag vector, both in F2[z]/(z^n). Then
```
x = G y,   G=(1+z)^r .
```
The response of a single launch is the first-hit Pascal kernel, so this is a bijective triangular coordinate change. No claim of prime realizability is required.

## Raw probes: exact saturation threshold

Define W(n,r) as the number of submasks of r smaller than n. Detecting a nonzero x of weight at most k requires reading all n individual y coordinates if and only if k>=W(n,r). For a missed index i, the innocent-looking zero transcript also admits y=z^i, with x=z^i G truncated. It contains exactly the submasks of r smaller than n-i, so has weight at most W. This also proves the adaptive lower bound by following the all-zero transcript. If k<W, omit index zero alone: the only nonzero missed output has weight W in x, and is ruled out. When n>=r+1 this is the exact threshold 2^popcount(r). Below threshold, in this longer range, a linear number of omissions are available: omit 0,r+1,2(r+1),... with their full inverse supports inside the block. Their shifted G masks are disjoint, so any nonzero output supported there has input weight at least W. For fixed raw probes recovering a k-sparse x, the exact saturation threshold is instead 2k>=W: a difference of two k-sparse words has weight at most 2k, and conversely any word of weight at most 2k splits into two k-sparse words.

In particular, at width 9 the inverse polynomial is 1+z+z^8+z^9. **Four possible contacts require every individual wall read, on every block length.** In a block with at least ten slots, just two possible contacts already force all individual probes for *fixed reconstruction*, not for detection. The earlier four-contact lower density is therefore not sharp.

## Pair comparisons: savings persist for every fixed k

Let m=floor(k/2)+1. Arrange m rails in the time block, each consisting of L payload slots followed by r guard slots. Put L=floor(n/m)-r, when positive, and read all guard and leftover slots individually (equivalently compare to a known zero). For each payload position compare each rail with the first via the marked two-flag XOR. These comparisons force every unseen y to have *identical payload* f on all rails and zero on the guards. Each rail then pays exactly weight(Gf) in x. There is no truncation or overlap since the r guards retain the entire output of polynomial multiplication within the rail. For nonzero f, Gf is nonzero of even weight (evaluate at z=1), so any hidden x costs at least 2m>k. This saves exactly L queries and needs at most (1-1/m)n+O(r) at fixed k. The cheapest undetected cost of this design is exactly 2m when L>P-r, where P is the least power of two at least r: choose f=(1+z)^(P-r), for which Gf=1+z^P. The count is for this design, not a claim that the all-width pair budget is optimal.

At width 9 and k=4, a three-rail comparison bank therefore saves asymptotically a third of the probes just where the single-flag interface saves none. A pair comparison is the marked K4 two-input edge read; the guard and phase labels must not be quotiented away. The prime cap and sparsity remain unproved.

## Replay of the raw threshold and disjoint omissions
```js
let runs=0;
const wt=x=>x.toString(2).replace(/0/g,"").length;
function mul(a,b){let v=0;while(b){if(b&1)v^=a;a<<=1;b>>=1;}return v}
for(let n=1;n<=10;n++)for(let r=1;r<=12;r++){
 const mask=(1<<n)-1;
 let g=0;for(let j=0;j<=r;j++)if((j&r)===j)g|=1<<j;
 const q=Array.from({length:n},(_,j)=>mul(g,1<<j)&mask);
 const k=2**wt(r);
 for(let j=0;j<n;j++)if(wt(q[j])>k)throw Error("single flag bound");
 let O=0;for(let j=0;j+r<n;j+=r+1)O|=1<<j;
 for(let yy=1;yy<=mask;yy++)if((yy&O)===yy&&wt(mul(g,yy)&mask)!==k*wt(yy))throw Error("disjoint support");
 for(let h=0;h<n;h++){
  let opt=n+1;
  for(let miss=0;miss<=mask;miss++){
   let ok=true;
   for(let y=miss;y;y=(y-1)&miss)if(wt(mul(g,y)&mask)<=h){ok=false;break;}
   if(ok)opt=Math.min(opt,n-wt(miss));
  }
  if((opt===n)!==(h>=Math.max(...q.map(wt))))throw Error("sharp threshold");
  runs++;
 }
}
console.log(runs);
```
The loop checks 660 choices of width, block length and budget, including every possible omission mask up to ten slots.
