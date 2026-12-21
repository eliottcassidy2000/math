# Two shifts and thirteen prefixes lower the continuous Collatz intercept to 9/8

In the continuous affine-envelope model, require **n > λK+9/8** instead of [λK+5/4](https://github.com/eliottcassidy2000/math/blob/6df20eb939fad32ebe76cba8f2b9840f7d265c3e/research/lagrange-collatz-eleven-step-envelope-height-five-fourths.md). The exact decay exponent is unchanged. This combines the [two-shift one-step potential](https://github.com/eliottcassidy2000/math/blob/c165a196d7546b674b2dde155dc29519f6ae7fe8/research/hadamard-collatz-exact-envelope-intercept-eight-fifths.md) with marked prefix cuts. The newer [integer residue argument at zero intercept](https://github.com/eliottcassidy2000/math/blob/2a269f1a6538acb7e5bd3afa8ae3d7cdc0596aa5/research/heraclitus-collatz-zero-intercept-cylinder-ballot-prefactor.md) uses a different certificate; here the scalar inequality holds at every real height.

Use even and odd maps w/2 and 3w/2+4/9. Conservatively retain an equality at w=1 and kill at w<1. Write q=log(log(2)/log(3/2))/log(3), ρ=(2^{-q}+(3/2)^q)/2, and V(w)=(w−5/8)^q−9/50 for w≥1. This function is positive and increasing. The thirteen-step killed expected V is at most ρ^13 V at every w≥1.

**Certificate.** An affine word i has map m_i w+c_i and one rational cutoff, the maximum initial input required for every prefix to stay at least 1. Between consecutive cutoffs the set of live words is fixed. Put y=w−5/8, a=9/50, R=ρ^13, and k_i=c_i+(m_i−1)5/8. The defect is
```
(mean_live(m_i^q)−R)y^q + (R−p_live)a
  + mean_live[(m_i y+k_i)^q−(m_i y)^q],
```
where all means have the fixed denominator 8192. The first coefficient is nonpositive by the sum over *all* words. A bracket with k_i≥0 is decreasing in y, so use the left endpoint; a bracket with k_i<0 is increasing, so use the right endpoint (or 0 at infinity). This pairs two endpoint readings instead of assuming the entire shifted defect is decreasing. The last unbounded interval is included. The check covers 3,978 rational cuts with no subdivisions; the largest paired-endpoint upper estimate is below −0.0020 before the error allowance.

The survival bound is V(1+1/λ)/V(1) times ρ^{13 floor(t/13)}. The cyclic-rotation lower bound for noncontracting multiplier prefixes gives the same exponent, just as before. This is not a statement about the stopping time of a prescribed positive integer.

**Replay and error allowance.** The cut ordering and sign of each k_i use exact small integer comparisons (all cross-products are below 2^53). Powers use outward fixed-point log/exp at the dyadic table nodes, and linear interpolation on [1,2]. The mantissa curvature is at most 1/4, hence the interpolation error is at most (1/4)/(8·2048²), below 7.5×10^-9. Scaling gives less than 8×10^-9 relative error before argument rounding. All power arguments are below 2^21 and at least 3/(8·8192), including the reconstructed affine arguments on live words. Thus their powers are below 2^11 and their derivatives below 256. The ordinary binary64 argument-rounding error in the displayed operations is below 2×10^-8 (even allowing 20 roundings at 2^21); its contribution is below 6×10^-6 per power. A product Q(m)Q(y) has interpolation relative error below 2×10^-8. Summing the three kinds of power terms in the averaged defect and allowing 8192 summation roundings gives total absolute error below 0.0002. The test insists on an upper estimate below −0.001. For the fixed-point routine, the log remainder is bounded by the atanh geometric tail with |z|≤.34, the exp remainder by the exponential tail with x≤8; both are below one unit at 32 decimal places.

```js

const P=10n**32n;
const exact=(n)=>[BigInt(n)*P,BigInt(n)*P];
const fl=(a,b)=>{if(b<=0n)throw Error('positive denominator');return a>=0n?a/b:-((-a+b-1n)/b)};
const lo=(a)=>a.reduce((u,v)=>u<v?u:v), hi=(a)=>a.reduce((u,v)=>u>v?u:v);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
function mul(a,b){const c=a.flatMap(x=>b.map(y=>x*y));return [fl(lo(c),P),-fl(-hi(c),P)]}
function div(a,b){if(b[0]<=0n)throw Error('division interval');const c=a.flatMap(x=>b.map(y=>fl(P*x,y)));return [lo(c),hi(c)+1n]}
const r=(a,b)=>div(exact(a),exact(b)),one=exact(1),zero=exact(0);
function smallLog(z){const x=div(sub(z,one),add(z,one));if(x[0]<0n||x[1]>P*34n/100n)throw Error('log range');const xx=mul(x,x);let t=x,s=zero;for(let j=0;j<40;j++){s=add(s,div(t,exact(2*j+1)));t=mul(t,xx);}s=mul(exact(2),s);return [s[0],s[1]+1n];}
const LN2=smallLog(exact(2));
function logPt(x){if(x<=0n)throw Error('log positive');let z=[x,x],k=0;
 if(x<P){while(z[0]<P){z=mul(z,exact(2));--k}}
 else while(z[1]>2n*P){z=div(z,exact(2));++k}
 return add(smallLog(z),mul(exact(k),LN2));
}
function log([a,b]){return[logPt(a)[0],logPt(b)[1]]}
function expPt(z){if(z<0n)return div(one,expPt(-z));if(z>8n*P)throw Error('exp range');let t=one,s=t;
 for(let i=1;i<=90;i++){t=div(mul(t,[z,z]),exact(i));s=add(s,t);}return [s[0],s[1]+1n];}
function exp([a,b]){return [expPt(a)[0],expPt(b)[1]]}
const pow=(a,b)=>exp(mul(b,log(a))),q=div(log(div(LN2,log(r(3,2)))),log(exact(3)));


const iq=q, ir=div(add(pow(r(1,2),iq),pow(r(3,2),iq)),exact(2));
let iR=one;for(let j=0;j<13;j++)iR=mul(iR,ir);
function dbl(z){if(z[1]-z[0]>10n**10n)throw Error('wide interval'); return Number(z[0]+z[1])/(2*Number(P));}
const M=2048,T=Float64Array.from({length:M+1},(_,j)=>dbl(pow(r(M+j,M),iq)));
const powers=Float64Array.from({length:43},(_,j)=>dbl(exp(mul(mul(exact(j-21),LN2),iq))));
const view=new DataView(new ArrayBuffer(8));
function Q(x){
 if(!(x>0&&x<2**21&&x>2**(-21)))throw Error('lookup range '+x);
 view.setFloat64(0,x);const k=((view.getUint32(0)>>>20)&2047)-1023;
 const t=(x*(2**(-k))-1)*M,i=Math.floor(t),u=t-i;
 return powers[k+21]*(T[i]+u*(T[i+1]-T[i]));
}
const rho=dbl(ir);

const K=13,N=2**K,R=dbl(iR),S=5/8,a=9/50;
let W=[[1,0,1,1]];const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let i=1;i<=K;i++)W=W.flatMap(([d,c,n,r])=>[1,3].map(m=>{const D=d*m,C=c*m+(m===3?4*2**i:0),p=9*2**i-C,h=9*D;if(p*r>n*h){const g=gcd(p,h);return [D,C,p/g,h/g]}return[D,C,n,r]}));
W.sort((a,b)=>a[2]*b[3]-b[2]*a[3]);const H=W.filter((v,i)=>i===W.length-1||v[2]*W[i+1][3]!==W[i+1][2]*v[3]); 
const e=W.map(([D,C])=>{const m=D/N, k=(8*C+45*(D-N))/(72*N);return [m,k,Q(m)];});
let max=-Infinity,where;
const check=(L,H,last,dd)=>{
const y=L-S,z=H-S; let g=(dd/N-R)*Q(y)+(R-(last+1)/N)*a;
let D=0;for(let i=0;i<=last;i++){const [m,c,p]=e[i];if(c<0&&H===Infinity)continue;const x=c>=0?y:z;D+=Q(m*x+c)-p*Q(x);}
return g+D/N;
};
let p=0,dd=0;for(let h=0;h<H.length;h++){const [,,n,r]=H[h],L=n/r,U=h+1<H.length?H[h+1][2]/H[h+1][3]:Infinity;
while(p<W.length&&W[p][2]*r<=n*W[p][3]){dd+=e[p][2];p++;}
const v=check(L,U,p-1,dd);if(v>max){max=v;where=[h,L,U,p];} if(v>-.001)throw Error('insufficient separation '+v);
}
if(H.length!==3978)throw Error('cut count');
console.log({cuts:H.length,max,where});

```
