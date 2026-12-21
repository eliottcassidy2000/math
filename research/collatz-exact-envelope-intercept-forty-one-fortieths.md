# Continuous Collatz exponent at intercept 41/40

The [21/20 boundary continuation certificate](./collatz-exact-envelope-intercept-twenty-one-twentieths.md) extends to **b=41/40**, sharpening the upper end of [the continuous transition bracket](./collatz-continuous-exponent-lower-intercept-three-quarters.md). Same exact exponent ρ*=0.965906553… and arbitrary λ>0. The proof is the same weighted Jensen comparison, with a longer but entirely integer-verified boundary ledger. No fixed-integer conclusion is asserted.

Keep W=max((1+1/λ)A,A+B/b) and the killed scalar upper updates W/2 and 3W/2+1/(2b). Put a=1293/1000, high-region potential H(W)=(W−a)^q*, and switch to H on W>64. On 1<W≤64 use the monotone rational interval table generated below, with step 1/1024. For W>128, both children remain high. The q*-tilted weights are 1−α,α with α=log₃2, and the same Jensen comparison gives
[
 E[H(W')]leρ_*(W-a+a(4α/3-1)+α/(3b))^{q_*}leρ_*H(W).
]
The second inequality follows from α<63093/100000 and 3ab>α(4ab+1), an exact rational comparison.

At the finite boundary, there are 64,512 low intervals and 65,536 high-transition intervals. The exact integer-power certificate uses the same q enclosure as before, and the factor 5003/5000 to bound the residual exponent 0.0001 on arguments below 192. Low and transition interval ratios are at most 0.965891045 and 0.965742700 respectively, strictly below 0.9659<ρ*. The positive table is monotone and ends below the high-region right limit. This proves a uniform all-real-height superharmonic potential.

The matching cycle-rotation lower bound is unchanged. Together with [Hadamard's refined lower-intercept obstruction](./hadamard-collatz-continuous-obstruction-through-845-over-1024.md), the critical continuous intercept now lies in (845/1024,41/40]. The finite real-zone ledger retains the continuation costs, while the exact high comparison uses only the common shifted frame. This is a narrowing of the model's phase-transition bracket, not a new restriction on the Collatz parity words of positive integers.

## Exact replay

```js
const L2=693147180559n,U2=693147180560n,L15=405465108108n,U15=405465108109n;
if(!(L2**1000n>U15**1000n*3n**488n&&U2**10000n<L15**10000n*3n**4881n&&100000n*U2<63093n*(L2+L15)&&5003n**10000n>192n*5000n**10000n))throw Error("constant interval");
const t=100000000n,u=71301285n,v=121880024n;
if(!(u**1000n*2n**488n<=t**1000n&&v**1000n*2n**488n<=t**1000n*3n**488n))throw Error("rho");
 // rho(.488)>0.965906545 minus <=5e-9 by rho''<1, hence rho*>.9659
const D=1024,R=64,N=(R-1)*D,S=1000000,rr=.96589;
function id(n,d){if(n<=d)return -1;if(n>R*d)return N;return Math.ceil((n-d)*D/d)-1}
const cache=new Map,T=BigInt(S)**1000n;
function high(n,d,up){let num=BigInt(1000*n-1293*d),den=BigInt(1000*d),key=num+":"+den+":"+up;if(cache.has(key))return cache.get(key);
 let z=BigInt((up?Math.ceil:Math.floor)(S*Math.pow(Number(num)/Number(den),.488))),L=z**1000n*den**488n,RR=T*num**488n;
 if(up?L<RR:L>RR)throw Error("power interval");
 if(up)z=(5003n*z+4999n)/5000n;let value=Number(z);cache.set(key,value);return value}
let E=[],O=[],Ev=[],Ov=[];
for(let i=0;i<N;i++){let n=D+i+1,en=n,ed=2*D,on=123*n+40*D,od=82*D,e=id(en,ed),o=id(on,od);E.push(e);O.push(o);Ev.push(e===N?high(en,ed,true):0);Ov.push(o===N?high(on,od,true):0)}
let V=new Float64Array(N);
for(let it=0;it<3000;it++){let diff=0;for(let i=0;i<N;i++){let e=E[i],o=O[i],x=((e<0?0:e===N?Ev[i]:V[e])+(o<0?0:o===N?Ov[i]:V[o]))/(2*rr);diff=Math.max(diff,Math.abs(x-V[i]));V[i]=x}if(diff<1e-6)break}
const W=[...V].map(Math.ceil);
if(W[0]!==380118||W[N-1]!==7517039||!W.every((x,i)=>x>0&&(!i||x>=W[i-1]))||W[N-1]>high(R,1,false))throw Error("monotonicity");
for(let i=0;i<N;i++){let e=E[i],o=O[i],z=(e<0?0:e===N?Ev[i]:W[e])+(o<0?0:o===N?Ov[i]:W[o]);if(10000*z>2*9659*W[i])throw Error("low");}
for(let k=R*D;k<2*R*D;k++){let n=k+1,e=id(n,2*D),z=(e===N?high(n,2*D,true):W[e])+high(123*n+40*D,82*D,true),den=2*high(k,D,false);if(10000*z>9659*den)throw Error("transition")}
console.log("exact 41/40 intercept",cache.size);

```
