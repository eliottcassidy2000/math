# Exact Collatz envelope exponent at intercept 21/20 by marked boundary continuation

Improve [Hadamard's 9/8 continuous intercept](./hadamard-collatz-thirteen-step-envelope-intercept-nine-eighths.md) and the [shifted potential proof](./collatz-joint-envelope-shifted-potential-exact-decay-exponent.md). A finite boundary continuation ledger plus a weighted Jensen comparison proves the exact same fair-parity residual exponent already for **n>λK+21/20**, for every λ>0. All endpoint tests include integer power certificates; the numerical iteration only proposes a potential.

Let b=21/20, q=q_*≈0.488077, ρ=ρ_*≈0.965906553. Keep the scalar joint envelope W=max((1+1/λ)A,A+B/b), with even and odd upper updates W/2 and 3W/2+1/(2b). Kill at W≤1. Set a=127/100. For W>24 use potential V(W)=(W−a)^q. On 1<W≤24 retain a monotone piecewise-constant positive potential on intervals of width 1/512, defined by the executable certificate below. V(W)=0 on killed states.

## Infinite high-region proof

For W>48 both children remain in the high region. Put Z=W−a. The shifted children are Z/2−a/2 and 3Z/2+a/2+1/(2b). Under the optimizing q, the normalized moment weights of these two branches are 1−α,α where α=log_3 2. Weighted concavity gives
[
 \tfrac12[V(W/2)+V(3W/2+1/(2b))]
 \le ρ\bigl(Z+a(4α/3-1)+α/(3b)\bigr)^q\le ρ Z^q.
]
The last inequality is exact since α<631/1000 and 3ab>α(4ab+1). This is the simultaneous matching cut: the even negative shift pays the odd positive shift, rather than separately bounding both by upward costs.

## Finite boundary proof

The interval table on (1,24] is monotone and its last value is less than the right-limit high potential. On each interval, use the largest child values at its right endpoint and the smallest parent value there (constant for the low part, its left endpoint for the high part). For all 11,776 low intervals and 12,288 high-transition intervals in (24,48], the exact rational upper/lower certificate bounds the ratio by 9659/10000<ρ. Thus V is a positive killed superharmonic potential on the entire real half-line, with min_{W>1}V(W)>0.

The following replay uses rational enclosure q∈(.488,.4881), established by comparing 3^q to ln2/ln(3/2). The natural logarithm bounds used there follow directly from the series log x=2Σ ((x−1)/(x+1))^(2i+1)/(2i+1); taking 21 terms for x=2 and x=3/2 gives the displayed 12-digit enclosures. For any high argument z=W−a in the finite ledger, 1<z<72, so z^.488≤z^q≤(2001/2000)z^.488, since 72<(2001/2000)^10000. Every rounded power is checked by raising to the 1000th power in exact integer arithmetic.

```js
const L2=693147180559n,U2=693147180560n,L15=405465108108n,U15=405465108109n;
if(!(L2**1000n>U15**1000n*3n**488n&&U2**10000n<L15**10000n*3n**4881n&&1000n*U2<631n*(L2+L15)&&2001n**10000n>72n*2000n**10000n))throw Error("constant interval");
const t=100000000n,u=71301285n,v=121880024n;
if(!(u**1000n*2n**488n<=t**1000n&&v**1000n*2n**488n<=t**1000n*3n**488n))throw Error("rho");
 // rho(.488)>0.965906545 minus <=5e-9 by rho''<1, hence rho*>.9659
const D=512,R=24,N=(R-1)*D,S=1000000,rr=.96585;
function id(n,d){if(n<=d)return -1;if(n>R*d)return N;return Math.ceil((n-d)*D/d)-1}
const cache=new Map,T=BigInt(S)**1000n;
function high(n,d,up){let num=BigInt(100*n-127*d),den=BigInt(100*d),key=num+":"+den+":"+up;if(cache.has(key))return cache.get(key);
 let z=BigInt((up?Math.ceil:Math.floor)(S*Math.pow(Number(num)/Number(den),.488))),L=z**1000n*den**488n,RR=T*num**488n;
 if(up?L<RR:L>RR)throw Error("power interval");
 if(up)z=(2001n*z+1999n)/2000n;let value=Number(z);cache.set(key,value);return value}
let E=[],O=[],Ev=[],Ov=[];
for(let i=0;i<N;i++){let n=D+i+1,en=n,ed=2*D,on=63*n+20*D,od=42*D,e=id(en,ed),o=id(on,od);E.push(e);O.push(o);Ev.push(e===N?high(en,ed,true):0);Ov.push(o===N?high(on,od,true):0)}
let V=new Float64Array(N);
for(let it=0;it<3000;it++){let diff=0;for(let i=0;i<N;i++){let e=E[i],o=O[i],x=((e<0?0:e===N?Ev[i]:V[e])+(o<0?0:o===N?Ov[i]:V[o]))/(2*rr);diff=Math.max(diff,Math.abs(x-V[i]));V[i]=x}if(diff<1e-6)break}
const W=[...V].map(Math.ceil);
if(W[0]!==377133||W[N-1]!==4574442||!W.every((x,i)=>x>0&&(!i||x>=W[i-1]))||W[N-1]>high(R,1,false))throw Error("monotonicity");
for(let i=0;i<N;i++){let e=E[i],o=O[i],z=(e<0?0:e===N?Ev[i]:W[e])+(o<0?0:o===N?Ov[i]:W[o]);if(10000*z>2*9659*W[i])throw Error("low");}
for(let k=R*D;k<2*R*D;k++){let n=k+1,e=id(n,2*D),z=(e===N?high(n,2*D,true):W[e])+high(63*n+20*D,42*D,true),den=2*high(k,D,false);if(10000*z>9659*den)throw Error("transition")}
console.log("exact 21/20 intercept",cache.size);
```

The same cyclic-rotation lower bound gives matching exponential rate log ρ, so the statement is an exact limit for the fair parity model. It still does not prove integer-address elimination. The finite comparison table is not an arbitrary numerical simulation: it is a uniform certified continuation potential on real intervals, glued to an analytic infinite tail. The exact Jensen cancellation is the analogue of the common optimal cut, while the low ledger explicitly retains the small-height excess.
