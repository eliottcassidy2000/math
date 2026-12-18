# Trim at the first low site: a quadrillion-site Collatz cycle quota

On [Banthia's stated trajectory and period-ratio inputs](https://github.com/anotb/collatz-density/blob/7c2ce7463fe6704c93c3d4f45f4f603062c4c1d4/cycles/README.md),
any nontrivial positive cycle has at least **1,036,164,209,601,336 odd
sites at or above twice its minimum**. The exact finite replay checks
1,148 candidate periods through 320 quadrillion ordinary steps.
A separate coarse tail covers longer periods. This excludes shapes,
not periods or cycles outright.

## Remove the start-band penalty

In the [sparse-excursion estimate](https://github.com/eliottcassidy2000/math/blob/c7ba6085f108038c5ef3ec776828c821788ebaa6/research/riemann-collatz-sparse-outside-window-phase-width-quota.md),
a window that begins high was charged as bad. Instead, for r+1 sites
allow at most d high sites anywhere (d<=r), where high means at least
twice the minimum m. Over all cyclic starts at most (r+1)s/(d+1)
windows are bad, by charging each high position once within each window.
Every good window has a well-defined first low index j<=d. Trim the
j high sites before it. The residual window starts low, has t=r-j
steps, and at most d-j later high sites. For fixed j each residual
terminal identifies at most one original window on the cycle, since
the cycle is a permutation. Thus trimming never assumes the discarded
high starts have bounded bands.

Let M(t,d'), B(t,d'), and W(t,d') be the exact counts from the earlier
phase compiler: number of path-and-cell pairs, summed terminal
scales, and summed normalized ideal terminal widths. Its terminal
primitive-mod-3 estimate for the residual window is
4M/3 + (Wm+tB)/3^(t+1). Summing the possible trims gives
```
k < [(r+1)/(d+1)]s + Σ_(j=0..d) [4M(r-j,d-j)/3
       + (mW(r-j,d-j)+(r-j)B(r-j,d-j))/3^(r-j+1)].
```
Use m < (0.72134754k−s/4)/(3Δ) from the same earlier log-phase
proof and rearrange the resulting affine inequality in s.
The first four exact quotas are 1036164209601336, 1144936199517671,
1254042855456233, and 1349526226639560. The shortest period uses r=59,d=14.
Trimming both ends is also legal, with h+1 placements for a total of h
trimmed high sites and required final band zero; it gives a weaker
bound at that period (1019626914614040).

## Exact replay

Reuse the unchanged phase compiler. Its rows are (d,r,M,B,Wscaled,F),
with normalized width Wscaled/F. Then aggregate the j-dependent
data and enumerate the period parameters directly. The nested loops
below check all admissible u,v up to the new cutoff using exact
rational log intervals.

```js
function rawData(){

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
function aggregate(raw){

const weights=[],by=new Map(raw.map(row=>[row[0]+","+row[1],row.map(BigInt)]));
for (let d=0;d<=26;d++)for(let r=d+1;r<=130;r++){
 const factor=by.get([0,r].join(","))[5]*3n**BigInt(r+1);
 let M=0n,W=0n,X=0n;
 for(let j=0;j<=d;j++){
  const [dd,t,m,B,w,f]=by.get([d-j,r-j].join(","));
  M+=m;W+=w*factor/(f*3n**(t+1n));X+=t*B*(factor/3n**(t+1n));
 }
 weights.push([BigInt(d),BigInt(r),M,W,X,factor]);
}
return weights;
}
const weights=aggregate(rawData().map(x=>x.map(String)));
const S=10n**65n,J=1n<<64n;
function logs(q){let x=0n;for(let j=0n;j<70n;j++)x+=2n*S/((2n*j+1n)*q**(2n*j+1n));const d=141n*q**139n*(q*q-1n);return [x,x+70n+(2n*S+d-1n)/d]}
const [lo2,hi2]=logs(3n),[lo3,hi3]=logs(2n),D0=300000000n;
const q=53715833n,p=85137581n,W=190000000n;
if((q*hi3-p*lo2)*W*3n*J+q*W*S>=3n*J*lo2)throw Error("phase approximation");
const num=72134754n,den=100000000n;
if(num*2n*lo2*W*2n*q<=den*(S*W*2n*q+2n*lo2*2n*q+2n*lo2*W))throw Error("mean constant");
const U=(k,s)=>216404262n*k-100000000n*s;
const F=[0n];let v=1n;for(let i=0;i<=202;i++){F.push(3n*F.at(-1)+(1n<<BigInt(v.toString(2).length)));v*=3n;}

const P=6815479227973696n,Q=4300088629776831n,p0=766512153894657n,q0=483615324366283n;
const H=320000000000000000n, rows=[];
for(let u=1n;(P+Q)*u<=H;u++)for(let v=0n;(P+Q)*u+(p0+q0)*v<=H;v++){
 const h=P*u+p0*v,k=Q*u+q0*v;
 const low=h*lo2-k*hi3, high=h*hi2-k*lo3;
 if(low>0n)rows.push([h+k,k,h]);else if(high>=0n)throw Error("undecided log sign");
}
let out=[];

for(const [N,k,h] of rows){const D=h*lo2-k*hi3;let best=0n,W;
 if(D<=0n)throw Error('log precision');
 for(const [d,r,m,w,X,f] of weights){const O=3n*k-4n*m;if(O<=0n)continue;
   const A=3n*D0*D;
   const num=(d+1n)*(f*A*O-3n*w*216404262n*k*S-3n*A*X);
   const den=3n*(f*A*(r+1n)-(d+1n)*75000000n*w*S);
   if(den<=0n||num<0n)continue;
   let a=num/den+1n;if(a>best){best=a;W=[d,r,m,w,X,f]}
 }
 out.push([N,k,best,W]);}

const best=out.reduce((a,b)=>a[2]<b[2]?a:b);
if(out.length!==1148||best[2]!==1036164209601336n)throw Error("replay");
```

## Tail

Beyond the new cutoff, k>k0=1.2·10^17 from h/k<8/5.
Reuse the earlier coarse d=5 untrimmed inequality (no phase compiler):
`k < (1+r/6)s + 4(r+1)P(r)/3 + 32P(r)m/3^(r+1)`.
The polynomial here is
`P(r)=1+Σ_(h=1..5) Σ_(j=1..h) [r^j/j!] binom(h−1,j−1) 4^(h−j)`.
Rhin's bound [as stated in Simons–de Weger, Lemma 12](https://math.deweger.net/papers/%5B35a%5DSidW-3n%2B1-v1.44%5B2010%5D.pdf#page=10)
gives m<(k/3)exp(13.3 log k+6.65). Put r=ceil(13.1 log k).
Divide by k and bound each term by its decreasing envelope at k0:
a positive polynomial in log k of degree at most six divided by
k or k^1.0838. At k0 use 39<log k0<40, log 3>1.098,
P(525)<389000000000, exp(6.65)<800. For s<=1036164209601335
the three ratios are respectively <0.765, <0.003, <0.001,
a contradiction. This covers unlisted periods without reusing a
numerical extrapolation from smaller cycles.
