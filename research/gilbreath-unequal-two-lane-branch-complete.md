# The unequal two-lane phase is one unique branch

The [global finite phase atlas](https://github.com/eliottcassidy2000/math/blob/9760548d226ba06ad439fcf860e9ae5f7492b6ae/research/euler-gilbreath-deficit-global-phase-atlas.md) and [the three- and four-lane closure](https://github.com/eliottcassidy2000/math/blob/c959ad8a63f6b0c6f8218d42afdebf28b7b62832/research/gilbreath-deficit-all-finite-phases.md) left one question: can unequal optimizers switch among themselves between total one and the first homogeneous transition? They do not. For **every 1<D<D_*** there is exactly one optimizer up to permutation. Its smaller deficit is below .33, and belongs to the strictly increasing branch D=x+y(x), where Δ'(y(x))=Δ'(x) and y(x)>c. The exact switch bracket improves to
```
1.033254 < D_* < 1.033256 .
```
At the switch just that unequal allocation and the equal one tie. Together with the finite-count results, this completes the optimizer classification for the Gaussian coefficient problem.

## Reducing the certificate to one-dimensional tests

Write q=Δ', and F_D(x)=Δ(x)+Δ(D−x). Only two lanes are possible in the range, by the [global two-lane regime](https://github.com/eliottcassidy2000/math/blob/e5d08f67a73920f0d407077e8c5d3439c4e9a8/research/gilbreath-two-lane-global-regime-through-tangent.md). Use Euler's [strict concavity of q](https://github.com/eliottcassidy2000/math/blob/4ecf5c7f98956aa7914e79f8156341382a7895a3/research/euler-gilbreath-coexistence-transversality.md), so q'=Δ'' decreases, and retain the original q unimodality about c. Put D₀=1.033254 and D₁=1.033256.

1. **Unique low branch.** For .02≤x≤.33, enclose y(x) from below on each x-interval using the larger endpoint q(x) and the strictly decreasing inverse of q on [c,1]. A grid of spacing .0001 proves Δ''(x)+Δ''(y(x))<0 using the left endpoints for both second derivatives. For x≤.02, q(x)≤6x≤.12<q(.98), so y(x)>.98 and Δ''(y(x))<−16/3≤−Δ''(x). Consequently D'(x)=1+Δ''(x)/Δ''(y(x))>0 throughout (0,.33]. Its left limit is one. The D₁ critical point in [.319284,.319285] certifies that it spans the whole range of totals needed. At that D₁ point the value is less than the equal split, using the interval and a Taylor upper bound; the absolute second derivative bound 10 follows from the certified Δ'' bounds at .31 and .72. For D₀ the trial x=.32 beats equality.

2. **Exclude .33≤x≤.45.** At D₁ a grid comparison proves F_D₁(x)<F_D₁(.32) throughout. A Taylor enclosure of radius .00005 on each grid uses the actual derivative interval and the same second derivative bound 10. For any possible optimizer in this range at smaller D, its larger lane is at least c; as D rises the gain relative to using smaller lane .32 strictly increases, since q(D−x)>q(D−.32) on the concave side. Thus this comparison excludes the whole strip for D≤D₁.

3. **Exclude x≥.45 except equality.** At D₀ the grid proves F'_D₀>0 from .44999 through .51, then proves F''_D₀<0 from .51 through .5166. Above .5166 both arguments are concave, so F'_D₀ remains positive up to the midpoint, where it vanishes. Consequently this strip loses to equality at D₀. Below D₀ it instead loses to the fixed competitor .32 via the same monotone fixed-smaller-lane comparison, since the .32 trial beats equality at D₀. Above D₀ it loses to equality by the strict centered-split comparison: carry its momentary contrast backward to D₀, where the corresponding smaller lane is still at least .44999.

The grid tests below use no floating operations except integer bit-length bookkeeping. The uniform lower bound for the negative stationary curvature in step 1 exceeds .000860 in magnitude; the upper root bracket at D₁ is exactly as stated; the upper gap bounds in steps 1 and 2 are about −9.38×10^(−8) and −1.077×10^(−7), and the lower gain at D₀ is about 1.0345×10^(−7). Endpoints cannot be other competitors: at x=D−1 transfer deficit away from the saturated lane, while x=D/2 is precisely the homogeneous choice.

## Replay

The exact log oracle comes from [the unit-deficit certificate](https://github.com/eliottcassidy2000/math/blob/3028d6bae03c8be4a93b6f0e061850788672dfa1/research/gilbreath-unit-deficit-global-exceptional-branch.md). For the first strip, q and Δ'' are enclosed using rational square-root brackets; for the others, q unimodality and decreasing Δ'' turn the grid into interval statements.

```js
const text=console.log;
const S=10n**18n;
function isqrt(n){if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
function sumlog(n,d){const a=n-d,b=n+d,aa=a*a,bb=b*b;let v=a,w=b,z=0n;for(let k=0;k<20;k++){z+=(2n*S*v)/(BigInt(2*k+1)*w);v*=aa;w*=bb;}return [z,z+21n];}
const L2=sumlog(2n,1n);
function logI(n,d){let e=0n;while(n<d){n*=2n;e--;}while(n>=2n*d){d*=2n;e++;}const [l,h]=sumlog(n,d);return e>=0n?[l+e*L2[0],h+e*L2[1]]:[l+e*L2[1],h+e*L2[0]];}
function u0(z,N){return isqrt((N*N-(N-z)**2n)*S*S/(N*N));}
function qI(z,N){if(z===N)return [0n,0n];const u=u0(z,N),v=u+1n;
  const l=logI(S+u,S-u)[0], h=logI(S+v,S-v)[1];
  const lo=l*S/(2n*v) -(S**3n/(S*S+u*u)+1n);
  const hi=h*S/(2n*u)+1n-S**3n/(S*S+v*v);
  return [2n*(N-z)*lo/N-1n,2n*(N-z)*hi/N+1n];
}
function di(z,N){const u=u0(z,N),v=u+1n,b=N-z;
 const [l,h]=logI(b*b,2n*N*N-b*b);
 return [l+u*logI(S+u,S-u)[0]/S,h+v*logI(S+v,S-v)[1]/S+1n];
}
const N=1000000n, D0=1033254n,D1=1033256n;
function ddI(z){const u=u0(z,N),v=u+1n,t=z*(2n*N-z),L=N*N;
 const n=L*(L+5n*t),m=(L+t)**2n;
 const alo=logI(S+u,S-u)[0]/2n,ahi=(logI(S+v,S-v)[1]+1n)/2n;
 const fl=u*n/m-ahi,fh=(v*n+m-1n)/m-alo;
 return [2n*fl*S**3n/(fl<0n?u**3n:v**3n)-3n,2n*fh*S**3n/(fh<0n?v**3n:u**3n)+3n];}
if(ddI(310000n)[1]>=5n*S||ddI(720000n)[0]<=-5n*S)throw Error("Taylor bound");
const cache=new Map(); function qj(z){if(!cache.has(z))cache.set(z,qI(z,N));return cache.get(z);}
function sqlo(D,z){return qj(z)[0]-qj(D-z)[1];} function sqhi(D,z){return qj(z)[1]-qj(D-z)[0];}
if(qj(980000n)[0]<=12n*S/100n||ddI(980000n)[1]>=-16n*S/3n)throw Error("small branch");
let max=-S;
for(let x=20000n;x<330000n;x+=100n){
 let l=516600n,h=999999n, target=qj(x+100n)[1];
 if(qj(l)[0]<target)throw Error("inverse bracket");
 while(h-l>1n){const b=(h+l)/2n;if(qj(b)[0]>=target)l=b;else h=b;}
 const A=ddI(x)[1]+ddI(l)[1];
 if(A>=0n)throw Error(["stationary",x,l,A].join());
 if(A>max)max=A;
}
let l=319000n,h=320000n;if(sqlo(D1,l)<=0n||sqhi(D1,h)>=0n)throw Error("upper root");
while(h-l>1n){const b=(h+l)/2n;if(sqlo(D1,b)>0n)l=b;else if(sqhi(D1,b)<0n)h=b;else throw Error("resolution");}
const equal=2n*di(D1,2n*N)[0];
const rootgap=di(l,N)[1]+di(D1-l,N)[1]-equal + (sqhi(D1,l)>0n?sqhi(D1,l):0n)/N + 5n*S/(N*N)+2n;
if(rootgap>=0n)throw Error(["rootgap",rootgap].join());
const baseLo=di(320000n,N)[0]+di(D1-320000n,N)[0];let worst=-S;
for(let x=330000n;x<=450000n;x+=100n){
 const g=di(x,N)[1]+di(D1-x,N)[1]-baseLo;
 const a=sqlo(D1,x),b=sqhi(D1,x),abs=b>-a?b:-a;
 const v=g+abs*50n/N+5n*S*2500n/(N*N)+2n;
 if(v>=0n)throw Error(["mid",x,v].join());if(v>worst)worst=v;
}
for(let x=449990n;x<510000n;x+=5n){if(qj(x)[0]-qj(D0-x-5n)[1]<=0n)throw Error(["large deriv",x].join());}
for(let x=510000n;x<516600n;x+=10n){if(ddI(x)[1]+ddI(D0-x-10n)[1]>=0n)throw Error(["large dd",x].join());}
const low=di(320000n,N)[0]+di(D0-320000n,N)[0]-2n*di(D0,2n*N)[1];if(low<=0n)throw Error(["lower",low].join());
text([max,l,h,rootgap,worst,low].map(String));
```

The two different ways to hold a comparison fixed—smaller lane for transfer and centered contrast for collapse—mirror the [marked same-frame principle](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd), the [whole-overlap versus local cost distinction](https://github.com/eliottcassidy2000/math/blob/bff447a87481a6ff1ffce147e59ecc9f10cff51b/research/gilbreath-strong-signal-growing-omissions-overlap.md), and the [finite compare-and-round switch](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md). This is a Gaussian coefficient classification, not a prime estimate.
