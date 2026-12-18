# Sparse-excursion windows force 863,948,984,423,251 high odd sites

On [Banthia's stated trajectory/period inputs](https://github.com/anotb/collatz-density/blob/7c2ce7463fe6704c93c3d4f45f4f603062c4c1d4/cycles/README.md),
any nontrivial positive cycle needs at least **863,948,984,423,251**
distinct odd sites at or above twice its minimum. The 447 listed periods
are checked with exact integers, and a separate coarse tail covers
longer periods. This restricts the shape, not the existence, of a cycle.

The new step is to count windows with a small number of visits above
the first band, rather than discard a window when its first exit occurs.
For exact terminal widths it combines the [marked band compiler](https://github.com/eliottcassidy2000/math/blob/07ee0f9dd0d2168a3dcc6de84f00ad740ada97e8/research/collatz-marked-multiband-mechanical-halving-compiler.md),
[primitive mod-3 terminal thinning](https://github.com/eliottcassidy2000/math/blob/3759a0b75c37a540c56bd7988eb7120ce82ebb60/research/hardy-collatz-reverse-itinerary-primitive-mod-three-budget.md),
and [log-phase reciprocal bound](https://github.com/eliottcassidy2000/math/blob/fd8d9703a24355dfe9361e8f06a39d325278a8b7/research/riemann-collatz-log-phase-rotation-reciprocal-budget.md).

## Lost windows pay for many high visits, not just one exit

Let k be the cycle's odd-site count, m its minimum, and s its count in
bands j>=1, where band j is [2^j m,2^(j+1)m). Examine the k overlapping
windows of r steps, with every cycle site used once as a start.
A good window starts in band zero and has at most d high sites in its
next r positions. Give a high start charge d+1 and each high later site
charge 1. Every bad window costs at least d+1. Summing all charges over
cyclic starts gives at most (1+r/(d+1))s bad windows. Endpoints need not
return to the lowest band. A good window has final band at most d,
because an upward odd step increases the band by at most one.

## Compile the phase first and charge the actual image intervals

Write λ=log₂3. For an ideal initial phase θ in [0,1), set
F_i=floor(θ+iλ). On a fixed ideal phase cell the step bound is
c_i=F_i−F_(i−1)−1 in {0,1}. If an actual itinerary in the cell has
named bands b_i, then its halving at step i is
a_i=b_(i−1)−b_i+c_i+1. Thus all allowed paths for that cell
are counted by a small dynamic program retaining current band and
high-site count: from b one may go to any 0<=b'<=b+c_i; increase
the high count iff b'>0. Start at b=0 and cap the count at d.

Here is why the ideal compiler applies to the actual +1 dynamics.
In the backward expression for total suffix halvings in the cited
compiler, the terminal cut {jλ} moves to the right by at most
ε=r/(3m ln 2). Its order and distance from 0,1 are preserved:
for r<=130, approximate λ by 85137581/53715833 as in the
phase bound. For 1<=j<=130, ||jλ||>1/(2·53715833), whereas
ε<1/(2·53715833) for m>=2^64. This also gives the gap between
any two cuts by subtracting their indices. Therefore any actual
terminal belongs to the corresponding *ideal terminal* interval
[t_lo,t_hi) enlarged only to the right by ε. The change to
ideal initial phase is rotation by −rλ; partitioning initial phase
at the cuts {−iλ} gives exactly those same ideal cells and words.

If the terminal band is b, the length of the actual terminal
interval is at most
```
2^b m (2^t_hi − 2^t_lo) + 2^b r .
```
Indeed 2^ε=exp(r/(3m))<=1+r/(2m) for the range in question,
and 2^t_hi<=2. Allowing the bound to extend beyond the top of a
band only weakens it. For a fixed band path and phase cell its
halving word is fixed. Candidate odd terminals are spaced 2·3^r,
and every third has a source divisible by 3, so an interval of
length L contributes fewer than 4/3 + L/3^(r+1) sites.
Since the cycle map is a permutation, each such terminal represents
at most one actual window on that cycle. Summing may overcount, never
undercount.

Let M count path-and-cell pairs, B=sum 2^b over the same pairs, and
W=sum 2^b(2^t_hi−2^t_lo). Then
```
k < (1+r/(d+1))s + 4M/3 + (Wm+rB)/3^(r+1).
```
The exact phase weight W matters: using full band width for each cell
would discard most of this gain. By the log-phase bound and the high-site
discount alone, m<(0.72134754k−s/4)/(3Δ). The replay substitutes that
upper bound in the displayed inequality. For the shortest listed
period the strongest tried parameters are r=59,d=15, with
M=105925394457207, B=132724887351222, W approximately
2120628862982. The first four quotas are
863948984423251, 955782357542054, 1048229833066918,
and 1127901451850418.

## Exact replay

In the compiler, ideal initial endpoints in 2^phase coordinates are
1,2 and 2^ceil(iλ)/3^i. Multiplying by 3^r removes the 3 denominators.
Normalizing the terminal bands of the ideal phase leaves powers of 2
as denominators of the fractional widths, so the code uses only exact
integer arithmetic. The source CSV is [pinned here](https://github.com/anotb/collatz-density/blob/7c2ce7463fe6704c93c3d4f45f4f603062c4c1d4/cycles/lengths.csv).

```js
function phaseWeights(){

const D=26,R=130,dim=D+1;
const Z=Array(dim*dim).fill(0n);Z[0]=1n;
let I=[{l:[1n,1n],u:[2n,1n],f:0,M:Z}],out=[];
const less=(a,b)=>a[0]*b[1]<b[0]*a[1];
const ln2=(a,b)=>{let l=a.toString(2).length-b.toString(2).length;return a<b*(1n<<BigInt(l))?l-1:l;};
function adv(M,c){let N=Array(dim*dim).fill(0n);for(let j=0;j<dim;j++){let S=0n;for(let b=D;b>=0;b--){S+=M[j*dim+b];let i=b+c;if(j<D&&i>0&&i<=D)N[(j+1)*dim+i]+=S;}
if(c&&j<D)N[(j+1)*dim+1]=S;
N[j*dim]=S;
}return N;}
let power=1n;
for(let r=1;r<=R;r++){
power*=3n;let h=power.toString(2).length, cut=[1n<<BigInt(h),power],J=[];
for(const s of I){let pieces=less(s.l,cut)&&less(cut,s.u)?[[s.l,cut],[cut,s.u]]:[[s.l,s.u]];
const U=[null,null];for(const [l,u] of pieces){let f=ln2(l[0]*power,l[1]),c=f-s.f-1;if(c<0||c>1)throw Error("bad step");U[c]??=adv(s.M,c);J.push({l,u,f,M:U[c]});}}
I=J;
let A=Array(dim).fill(0n),B=Array(dim).fill(0n),W=Array(dim).fill(0n);
for(const {l,u,f,M} of I){const delta=(u[0]*(power/u[1])-l[0]*(power/l[1]))*(1n<<BigInt(h-f));
for(let j=0;j<dim;j++)for(let b=0;b<dim;b++){const x=M[j*dim+b];if(!x)continue;const y=x<<BigInt(b);A[j]+=x;B[j]+=y;W[j]+=delta*y;}}
let a=0n,b=0n,w=0n;
for(let d=0;d<=D;d++){a+=A[d];b+=B[d];w+=W[d];out.push([BigInt(d),BigInt(r),a,b,w,1n<<BigInt(h)]);}
}
return out;
}
const weights=phaseWeights();
const S=10n**65n,J=1n<<64n;
function logs(q){let x=0n;for(let j=0n;j<70n;j++)x+=2n*S/((2n*j+1n)*q**(2n*j+1n));const d=141n*q**139n*(q*q-1n);return [x,x+70n+(2n*S+d-1n)/d]}
const [lo2,hi2]=logs(3n),[lo3,hi3]=logs(2n),D0=300000000n;
const q=53715833n,p=85137581n,W=190000000n;
if((q*hi3-p*lo2)*W*3n*J+q*W*S>=3n*J*lo2)throw Error("phase approximation");
const num=72134754n,den=100000000n;
if(num*2n*lo2*W*2n*q<=den*(S*W*2n*q+2n*lo2*2n*q+2n*lo2*W))throw Error("mean constant");
const U=(k,s)=>216404262n*k-100000000n*s;
const F=[0n];let v=1n;for(let i=0;i<=202;i++){F.push(3n*F.at(-1)+(1n<<BigInt(v.toString(2).length)));v*=3n;}
const rows=csv.trim().split(/\r?\n/).slice(1).map(a=>a.split(",").slice(0,3).map(BigInt));

let out=[];

for(const [N,k,h] of rows){const D=h*lo2-k*hi3;let best=0n,W;
 if(D<=0n)throw Error('log precision');
 for(const [d,r,m,B,w,f] of weights){const O=3n*k-4n*m;if(O<=0n)continue;
   const A=D0*D*3n**(r+2n);
   const num=(d+1n)*(f*A*O-3n*w*216404262n*k*S-9n*f*D0*D*r*B);
   const den=3n*(f*A*(d+1n+r)-(d+1n)*75000000n*w*S);
   if(den<=0n||num<0n)continue;
   let a=num/den+1n;if(a>best){best=a;W=[d,r,m,B,w,f]}
 }
 out.push([N,k,best,W]);}

const best=out.reduce((a,b)=>a[2]<b[2]?a:b);
if(out.length!==447||best[2]!==863948984423251n)throw Error("replay");
```

## Unlisted longer periods, without the exact phase compiler

For any fixed band word, at most r+1 real itinerary intervals follow
from the [finite one-cut argument](https://github.com/eliottcassidy2000/math/blob/e7d679eb8927762064d41165a7c08d104d13b986/research/littlewood-collatz-marked-multiband-finite-exact-cylinder-count.md).
Their disjoint terminal widths sum to at most 2^b m in final band b.
Using d=5, the number of band paths is at most the polynomial
```
P(r)=1+Σ_(h=1..5) Σ_(j=1..h) [r^j/j!] binom(h−1,j−1) 4^(h−j).
```
To see this, h high slots in j runs have binom(h−1,j−1) positive run
length compositions and at most binom(r−h+1,j) placements. In one
run of length t the positive band heights start at 1 and can increase
by at most 1 per move, so the number of paths is Catalan(t) <=4^(t−1)
(the standard nonnegative area sequences of Dyck paths). The product
over runs gives 4^(h−j). Terminal band b<=5 gives the width bound
```
k < (1+r/6)s + 4(r+1)P(r)/3 + 32P(r)m/3^(r+1).
```
For lengths above the 447-row cutoff k>k0=7.6·10^16. Rhin's
bound [as stated in Simons–de Weger, Lemma 12](https://math.deweger.net/papers/%5B35a%5DSidW-3n%2B1-v1.44%5B2010%5D.pdf#page=10)
gives m<(k/3)exp(13.3 log k+6.65). Put r=ceil(13.1 log k);
then r<=13.1 log k+1 and 3^r>=k^(13.1 log 3). Each of the three
terms after division by k is bounded above by its monotone envelope
at k0 (a positive polynomial of degree <=6 in log k divided by k
or by k^1.0838). Using log k0<39, log k0>38, log 3>1.098,
P(512)<345000000000, exp(6.65)<800, the three envelopes for
s<=863948984423250 are respectively <0.982, <0.004, <0.002.
Their sum is below 1, contradiction. Hence no longer period can
lower the quota. This argument does not rerun either the reported
trajectory lower bound or the upstream Lean proof.
