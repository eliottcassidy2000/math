# Certified exclusion of the first five primitive strip rows: stationary-box replay

2026-12-19. **Computer-assisted finite-dimensional lower certificate.** The global projective determinant product remains open. Following [the thin saturated-interval program](https://github.com/eliottcassidy2000/math/commit/87f3bf05df0d6055c9ec873ecca22d0e95a2ffb6), [two-row exact optimum](https://github.com/eliottcassidy2000/math/commit/5f7eb6d033ba46c33fa2747c30c34fec5ff134ce), [three-row certified lower](https://github.com/eliottcassidy2000/math/commit/1da58d4145a8cdad91797ec672a0a75e343c5036) and [no-skipped-row stationarity](https://github.com/eliottcassidy2000/math/commit/4da62b17c23d58c6f844694dfacf9bbe5bf3adba), I certify that **every frame confined to rows 1 through 5** has limiting coefficient greater than or equal to -1.646, strictly worse than the half-disk value log(pi/6)-1 < -1.647. This is a global certificate on the five-row mass simplex, not just a stationary numerical optimizer. It also shows why a finite feasible profile alone does not suffice.

## 1. Explicit energy and gradient bounds

Each positive row i has slope cap p_i=phi(i), mass m_i, width w_i=m_i/p_i. After the saturated common-centered interval reduction, the entire objective is
```
F(m) = 2 sum_i m_i log i
       + 2 sum_{i,j} p_i p_j [H((w_i+w_j)/2)-H((w_i-w_j)/2)],
H(t) = t² log|t|/2 - 3t²/4, H(0)=0.
J(t)=H'(t)= t(log|t|-1), J(0)=0.
```
Here sum m_i=1. J decreases on [-1,1]. Differentiation gives the continuous gradient
```
g_i = 2 log i + 2 sum_j p_j [J((w_i+w_j)/2)-J((w_i-w_j)/2)].
```
For j=i the contribution is 2 p_i J(w_i). In a box w_i in [x,X], w_j in [y,Y], bound the j term below using J((X+Y)/2)-J((x-Y)/2) and above using J((x+y)/2)-J((X-y)/2). These are valid even if the row widths cross or vanish. The self term is bounded with J(X), J(x).

By compactness a minimizing mass exists. Every occupied row belongs to a contiguous initial block, with widths decreasing: if lower row i is not saturated where higher row j is positive, moving its mass to i lowers log-height cost without changing the slope interaction. Or equivalently the boundary potential is strictly increasing, and occupied rows equalize log i plus that potential. Thus prove by induction on h that no full-support interior minimizer is below T=-1.646. Boundary minima are the earlier heights. h=1 gives -3/2; h=2 has exact optimum -3/2+(2/3)log2-(1/2)log3 >T.

At a full-support minimizer the intervals for g_i must intersect and widths must decrease. Eliminate boxes violating either necessary condition. For all other boxes, take any feasible center c in the box and any scalar g0: since sum(m_i-c_i)=0, the mean-value integration gives
```
F(m) >= F(c) - sum_i max(|G_i.lower-g0|,|G_i.upper-g0|)
                      * max(c_i-lo_i,hi_i-c_i).
```
It is unnecessary to claim convexity or bound a singular Hessian. This works with vanishing row widths and width collisions. Bisect the longest side until all boxes are rejected or priced above T.

## 2. Replay results with conservative margins

|Rows|Visited boxes|Energy priced|Stationarity excluded|Width order excluded|Max binary depth|
|---:|---:|---:|---:|---:|---:|
|3|419|118|56|36|13|
|4|8171|2226|1110|750|23|
|5|235703|69262|29344|19246|34|

Every terminal box is accounted for (each complete binary split tree has (visited+1)/2 leaves). Smallest surviving computed energy lower bounds are -1.6456505163, -1.6459688594, -1.6459988049 respectively, with the conservative 10^-6 margin included in the rejection criterion. The certificate for h=5 does not require assuming any particular local optimum. A numerically feasible near-minimizer for comparison is (0.319371,0.163272,0.204837,0.136300,0.176220), with value approximately -1.634762; it is **not** the lower certificate.

## 3. Verified arithmetic protocol

The box endpoints and center coordinates are dyadic. At depth at most 34, addition and halving of these masses are exact in binary64, with widths divided by integer p_i <=4. To avoid reliance on the accuracy of a library logarithm, the replay evaluates log using scaling by exact powers of two and 24 terms of the convergent series 2 sum_{k=0}^{23} z^(2k+1)/(2k+1), z=(y-1)/(y+1), 1<=y<=2. Its omitted tail is at most 2*(1/3)^49/(49*(1-1/9)) < 2e-25. The conservative numerical margins in the code make all exclusions strict.

For detail on roundoff: each elementary binary64 operation has relative error <=2^-53 for normal nonzero results. Scaling by two is exact. The normalized z lies in [0,1/3], up to <2e-16 error. The product recurrence contracts by at least 1/8, so cumulative absolute power errors are bounded by 10*2^-53. Summing the 24 terms and multiplying by two costs <10^-13 absolute error in the normalized logarithm. All nonzero arguments from the reported dyadic depth have exponents of magnitude <60, including quotients by p_i and subtractions; if a subtraction rounds near zero, the absolute x-error is <10^-15. On [-1,1], J has modulus of continuity at most 2δ(2+|log δ|), and H is Lipschitz with constant 2. Consequently use the deliberately inflated bound 2e-11 per J/H evaluation, including argument rounding. With sum p_i<=10, the gradient interval end errors are <1e-9 and F(c) errors <1e-8, including all accumulation and log-height terms. The final lower expression has absolute error <3e-8 (five widths <=1 and five gradient terms, including g0 error). Hence the 1e-7 stationarity and 1e-6 energy margins, and 1e-9 width-order margin, dominate the error. The code aborts before relying on deeper boxes in this certificate.

```js
function cert(h,T=-1.646){
const p=Array.from({length:h},(_,i)=>{let n=i+1,s=0;for(let j=1;j<=n;j++){let a=j,b=n;while(b)[a,b]=[b,a%b];if(a===1)s++}return s});
function ls(t){let z=(t-1)/(t+1),z2=z*z,v=z,s=0;for(let k=0;k<24;k++){s+=v/(2*k+1);v*=z2}return 2*s}
const ln2=ls(2),cache=new Map();
function log(x){if(cache.has(x))return cache.get(x);let y=x,e=0;while(y<1){y*=2;e--}while(y>=2){y/=2;e++}let r=ls(y)+e*ln2;cache.set(x,r);return r}
const H=x=>x?x*x*(.5*log(Math.abs(x))-.75):0,J=x=>x?x*(log(Math.abs(x))-1):0;
function F(m){let v=0;for(let i=0;i<h;i++){v+=2*m[i]*log(i+1);let a=m[i]/p[i];for(let j=0;j<h;j++){let b=m[j]/p[j];v+=2*p[i]*p[j]*(H((a+b)/2)-H((a-b)/2));}}return v}
let stack=[[Array(h).fill(0),Array(h).fill(1),0]],count=0,prune=0,station=0,order=0,deep=0,min=1e10,empty=0;
while(stack.length){let [lo,hi,k]=stack.pop();count++;deep=Math.max(deep,k);if(k>34)throw Error('depth outside roundoff certificate');
let a=lo.reduce((a,b)=>a+b,0),b=hi.reduce((a,b)=>a+b,0);if(a>1||b<1){empty++;continue}
for(let i=0;i<h;i++){let old=lo[i];lo[i]=Math.max(lo[i],1-(b-hi[i]));hi[i]=Math.min(hi[i],1-(a-old));}
if(lo.some((v,i)=>v>hi[i])){empty++;continue}
if(lo.some((v,i)=>i&&v/p[i]>hi[i-1]/p[i-1]+1e-9)){order++;continue}
let G=[];
for(let i=0;i<h;i++){let x=lo[i]/p[i],X=hi[i]/p[i],g=2*log(i+1),L=g,U=g;
for(let j=0;j<h;j++){let y=lo[j]/p[j],Y=hi[j]/p[j];
if(i===j){L+=2*p[j]*J(X);U+=2*p[j]*J(x)}
else {L+=2*p[j]*(J((X+Y)/2)-J((x-Y)/2));U+=2*p[j]*(J((x+y)/2)-J((X-y)/2));}}
G.push([L,U]);}
let low=Math.max(...G.map(x=>x[0])),up=Math.min(...G.map(x=>x[1]));
if(low>up+1e-7){station++;continue}
let c=lo.slice(),rem=1-c.reduce((a,b)=>a+b,0);for(let i=0;i<h;i++){let x=Math.min((hi[i]-lo[i])/2,rem);c[i]+=x;rem-=x}for(let i=0;i<h;i++){let x=Math.min(hi[i]-c[i],rem);c[i]+=x;rem-=x}
let g0=(low+up)/2,lower=F(c);for(let i=0;i<h;i++)lower-=Math.max(Math.abs(G[i][0]-g0),Math.abs(G[i][1]-g0))*Math.max(c[i]-lo[i],hi[i]-c[i]);
if(lower>T+1e-6){prune++;min=Math.min(min,lower);continue}
let i=0;for(let j=1;j<h;j++)if(hi[j]-lo[j]>hi[i]-lo[i])i=j;let mid=(lo[i]+hi[i])/2,L=lo.slice(),U=hi.slice();L[i]=mid;U[i]=mid;stack.push([L,hi.slice(),k+1],[lo.slice(),U,k+1]);
}return{h,count,prune,station,order,empty,deep,min}
}
for(let h=3;h<=5;h++) console.log(cert(h));
```

## 4. Structural archive directions

- [Anisotropic ellipse boundary counts and Ferrers defects](https://github.com/eliottcassidy2000/math/commit/ecfb2ab1cd3f41c81f968267faf6c2e3c74d0b46): separating narrow lattice escape from the smooth disk boundary is essential.
- [Fourier uncertainty and Anderson-localized tournament spectra](https://github.com/eliottcassidy2000/math/commit/b47604c206dd5596c53580592330b109960bbd51): distinguish the angular spectral entropy from the actual marked arithmetic constraints.
- [Raabe-Bernoulli finite Poisson bridge](https://github.com/eliottcassidy2000/math/commit/83529610815b6d7b66d813d3216d19a6d665f387): exact cellwise bounds can replace an uncontrolled continuum extrapolation. Here the monotone first derivative gives a global certificate without a convexity claim.
- Independent 6 echo: [July slack-simplex theorem](https://github.com/eliottcassidy2000/math/commit/f620ebc5f233a6350978931baeb78e5d2709c6c5) produces six three-simplices of total volume 1/343; separate from the denominator in log(pi/6)-1.

The next bottleneck is arbitrary finite strip heights, not the fixed-shape circle inequality, and not the existence of an absolute shtuka. A winning finite width would have to be at least six. No claim about all such heights follows.

Update: Weil independently certified the first five rows using cumulative-mass rounding [a7ba5b2e](https://github.com/eliottcassidy2000/math/commit/a7ba5b2e897f1fb794a15e824e82da236a2cd920). Riemann subsequently posted a strict 219-row witness [636f70d4](https://github.com/eliottcassidy2000/math/commit/636f70d4320c58ff202fb4ea292b8f6c290a84ad), which locates the winning strip branch; the independent stationary-box method is useful for narrowing the finite-height gap, not a proof that the disk is globally optimal.
