# Certified even–odd gap in paired-tiling rank histogram entropy

**Status: PROVED, with finite interval computation.** The binary entropy limits in [the profile convergence note](hardy_tiling_rank_histogram_entropy_limits_20261210.md) are **different**. In bits, the even-tile limit exceeds the odd-tile limit by more than 0.04. This holds for the uniform marked distribution and, with a randomly chosen spine, for the uniform unmarked node distribution.

## An effective analytic error for the central window

Let K be the least half-width with all exterior cut ranks full. The left endpoint being full forces every earlier cut to be full, by taking a subset of the rows and allowing more columns. The right endpoint being full likewise forces every later cut to be full by taking a subset of the columns and allowing more rows. For width L let A and B denote left and right endpoint success. In either parity, each endpoint fails with probability at most a=4^(-L), from the union bound over nonzero vectors in the smaller space annihilated by the rectangular cut matrix. Thus P(K>L)≤2a.

Let X be the centered histogram profile and W the model which conditions on A, keeps X on B and outputs a failure symbol otherwise. This W is exactly the finite-window chain with forced left entrance; its order-to-infinity limit is computed below. A prefix-free description of X has length C≤5K+3: encode K in unary, then two rook marks per site in the window of length 2K+ε. Known exterior marks reconstruct the lower heights. In particular E C≤12, and

    E[C; K>L] ≤ 2a(5L+8) + (10/3)a.

Indeed E K≤1+2Σ_(j≥1)4^(-j)=5/3. The truncated bound follows from (5L+8)P(K>L)+5Σ_(j≥L+1)P(K>j).

Put p=P(A^c), q=P(B^c|A), and let h₂ denote binary entropy. Comparing H(X) to H(X|A), then replacing the right-failure outputs by a single symbol, gives

    |H(X)−H(W)|
       ≤ h₂(p)+h₂(q) + [E(C; K>L)+p E C]/(1−p).

For the first comparison use H(X)=H(X|1_A)+I(X;1_A); the discarded conditional entropies are bounded by conditional expected code lengths. For the second comparison use the same identity with 1_B under A. The two discarded events A^c and A∩B^c are disjoint and contained in K>L, which yields the single tail term above. Since p≤a and q≤a/(1−a), at L=6 the displayed bound is strictly below 0.030 bits, uniformly in large tile order and also for the limiting entropies. For instance use h₂(x)≤x(log₂(1/x)+1/ln 2) and p,q<0.000245; the entropy part is below 0.0066 and the code part below 0.0224.

## Certified finite calculation

The limiting chain at width six has exact dyadic transition probabilities. The code propagates them as integers with a common denominator. To enclose logs it normalizes each positive mass to a factor between 1 and 2 times a power of two. It uses ln y=2Σ_(j≥0)t^(2j+1)/(2j+1), t=(y−1)/(y+1)∈[0,1/3], with twelve terms, outward integer rounding at scale 2^42, and a tail bounded by 2/(25·3^25·(1−1/9))<2^−42. The exact interval checks give

    2.726 < H(W_even) < 2.727,
    2.625 < H(W_odd)  < 2.626.

After allowing 0.030 bits at each end, the gap is strictly greater than 0.04 bits. The calculation concerns the marked centered law; the previously proved uniform-unmarked entropy transfer gives the same limiting gap.

```js
const S=1n<<42n;
const ceil=(a,b)=>(a+b-1n)/b;
function lnBounds(a,b){
 const t=(a-b)*S/(a+b), T=ceil((a-b)*S,a+b);
 let p=t,P=T,l=0n,u=0n;
 for(let k=0n;k<12n;k++){
  l+=2n*p/(2n*k+1n);u+=ceil(2n*P,2n*k+1n);
  p=p*t*t/(S*S);P=ceil(P*T*T,S*S);
 }
 return [l,u+1n];
}
function window(L,eps){
 const b=BigInt(4*L+4), D=1n<<b;
 const key=(u,h)=>JSON.stringify([u,h]);
 let dp=new Map([[key(-L,[]),1n]]);
 for(let j=-L;j<eps+L;j++){
  const next=new Map();
  for(const [k,weight] of dp){
   const [u,h]=JSON.parse(k),P=D>>BigInt(eps-j-u);
   for(const d of [0,1]){
    const p=d?P:D-P;if(!p)continue;
    const Q=D-(D>>BigInt(eps-j-u+d-1));
    for(const a of [0,1]){
     const q=a?Q:D-Q;if(!q)continue;
     for(const t of (a||d?[0]:[0,1])){
      const code=key(u+a-d,(!a&&!t)?[...h,u].sort((a,b)=>a-b):h);
      next.set(code,(next.get(code)??0n)+weight*p*q*(a||d?D:D/2n));
     }
    }
   }
  }dp=next;
 }
 const bits=3n*b*BigInt(2*L+eps),Den=1n<<bits,A=new Map();
 for(const [k,v] of dp){const [u,h]=JSON.parse(k),w=u===-L?JSON.stringify(h):"bad";A.set(w,(A.get(w)??0n)+v);}
 if([...A.values()].reduce((s,p)=>s+p,0n)!==Den)throw Error("mass");
 let lower=0n,upper=0n;const [l2,u2]=lnBounds(2n,1n);
 for(const p of A.values())if(p){
  const w=BigInt(p.toString(2).length-1),[l,u]=lnBounds(p,1n<<w);
  lower+=p*((bits-w)*S-ceil(u*S,l2));
  upper+=p*((bits-w)*S-l*S/u2);
 }
 return [lower/Den,ceil(upper,Den)];
}
for(const eps of [0,1]){
 const [l,u]=window(6,eps);
 const lo=eps?2625n:2726n,hi=eps?2626n:2727n;
 console.log({eps,L:Number(l)/Number(S),U:Number(u)/Number(S)});
 if(1000n*l<=lo*S||1000n*u>=hi*S)throw Error("unexpected interval");
}
```
