# Repeated-110 phase bank: a certified near-minimax subsequence
Source: Nemenyi's atomic jump law (a71cc39d148ea79af68048029389d5ce2191aa2b) and Weil/Hardy's equal-grid blow-up. Define a=log2(3), p=4/a-2, theta=log(p/(1-p)), u=(1-p)exp(theta/a), J0=Psi(0)>0, and q_t=J_t/J0. The phase bank function is H(alpha)=||sum_{t>=0} q_t B(s+t alpha)||_infinity, B=1/2-{s}. An M-grid has M E_M/J0=H({M/a})+O(1/M).

Every H(alpha)>=1/2, since the atom at t=0 jumps by at least one and all jumps positive. Finite head H_N is continuous in alpha even at colliding atoms: all jump masses positive, and splitting a cluster in vanishing neighborhoods keeps the intermediate values between its two limiting sides. On the complementary intervals translations converge uniformly. The uniform tail ||H-H_N||<=sum_{t>N}q_t/2 gives continuity of H. Thus its range is an interval, and its minimum is the exact liminf over equal bank sizes by irrational rotation. Moreover on each Farey cell of order N, every left/right jump value is affine in alpha; max of their absolute values is convex. This gives a finite linear-envelope minimax compiler for H_N, with uniform certified tail. It is not necessary to assume that the best alpha is rational or that the infinite minimax equals 1/2.

## Certified 27-digit enclosure
For alpha =
0.43390062626289234816147160056589998977866130622850
the proof below uses integer fixed point only and certifies
 1/2 <= liminf_{M->infinity} M E_M/J0 <= 1/2 + 3*10^-28.
The bound is an enclosure, not a proof of equality. The nonzero head jumps peak below 0.499398 at this phase; the t=0 seam is the decisive contact. Unlike worst-case grids (G(1)/(2J0) about 1.92), a subsequence saturates the universal positive-atom lower bound to 27 decimal places. This is not a fixed multiplier orbit test.

## Exact replay (JavaScript, BigInt)
All interval endpoints scaled by Q=10^80. Logs via atanh series to 200 terms, positive arguments at most 3; exp series to 100 terms, argument <=1/2. Both omitted tails <1/Q (atanh ratio <=0.501, exp factorial tail), so the final upper bound is increased one integer unit. For positivity all arithmetic interval operations below have nonnegative operands. For q_t recurrence use exact integer cutoff 3^r>2^t. The tail bound follows from the exponential Markov inequality with tilt 1/2:
 q_t <= [u (1+exp(1/2))/exp(1/(2a))]^t < (978/1000)^t.
Thus sum after N=3000 is bounded by the geometric series using exact rational powers. Fixed point product errors propagate in the explicit lower and upper recurrence, not a floating-point tolerance.

```js
const Q=10n**80n,P=10n**50n;
const C=n=>[BigInt(n)*Q,BigInt(n)*Q];
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]];
const sub=(a,b)=>[a[0]-b[1],a[1]-b[0]];
const mul=(a,b)=>[a[0]*b[0]/Q,(a[1]*b[1]+Q-1n)/Q];
const div=(a,b)=>[a[0]*Q/b[1],(a[1]*Q+b[0]-1n)/b[0]];
const rat=(a,b)=>div(C(a),C(b));
function ln(x){
 let y=div(sub(x,C(1)),add(x,C(1))),y2=mul(y,y),v=y,s=C(0);
 for(let k=0;k<200;k++){s=add(s,div(v,C(2*k+1)));v=mul(v,y2)}
 s=mul(s,C(2));s[1]+=1n;return s
}
function exp(x){
 let w=C(1),s=w;
 for(let k=1;k<=100;k++){w=div(mul(w,x),C(k));s=add(s,w)}
 s[1]+=1n;return s
}
const a=div(ln(C(3)),ln(C(2))),p=sub(div(C(4),a),C(2));
const theta=ln(div(p,sub(C(1),p)));
const u=mul(sub(C(1),p),exp(div(theta,a)));
const base=div(mul(u,add(C(1),exp(rat(1,2)))),exp(div(rat(1,2),a)));
if(base[1]>=978n*Q/1000n)throw Error("tail");
const N=3000;
let vL=Array(N+1).fill(0n),vU=vL.slice();
vL[0]=vU[0]=Q;
let wL=[Q],wU=[Q],three=1n,r0=0,two=1n;
for(let t=1;t<=N;t++){
 two*=2n;while(three<=two){three*=3n;r0++}
 let nL=Array(N+1).fill(0n),nU=nL.slice(),sL=0n,sU=0n;
 for(let r=r0;r<=t;r++){
  nL[r]=(vL[r]+(vL[r-1]??0n))*u[0]/Q;
  nU[r]=((vU[r]+(vU[r-1]??0n))*u[1]+Q-1n)/Q;
  sL+=nL[r];sU+=nU[r]
 }
 wL.push(sL);wU.push(sU);vL=nL;vU=nU
}
const phase=43390062626289234816147160056589998977866130622850n;
let mod=x=>((x%P)+P)%P;
let error=wU.reduce((s,v,i)=>s+v-wL[i],0n),H=0n,tMax=-1,peakNonZero=0n;
const res=wL.map((_,t)=>mod(BigInt(t)*phase));
let val0=0n;
for(let t=0;t<=N;t++)val0+=wL[t]*(P-2n*res[t]);
let arr=res.map((r,t)=>[mod(-r),t]).sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0);
let W=wL.reduce((a,b)=>a+b,0n),val=val0,last=0n;
for(let k=0;k<arr.length;){
 let x=arr[k][0],jump=0n,t=arr[k][1];
 while(k<arr.length&&arr[k][0]===x){jump+=2n*P*wL[arr[k][1]];k++}
 let before,after;
 if(x===0n){after=val;before=val-jump}
 else{before=val-2n*W*(x-last);after=before+jump;val=after;last=x}
 const cand=[before,after].map(v=>v<0n?-v:v).reduce((a,b)=>a>b?a:b);
 if(cand>H){H=cand;tMax=t}
 if(t>0&&cand>peakNonZero)peakNonZero=cand;
}
let tail=((978n**BigInt(N+1))*Q*1000n+22n*1000n**BigInt(N+1)-1n)/(22n*1000n**BigInt(N+1));
let Hup=(H+2n*P-1n)/(2n*P)+(error+tail+1n)/2n;
if(Hup>Q/2n+3n*Q/10n**28n)throw Error("enclosure");
console.log(String(Hup-Q/2n),String(tail),String(error),tMax);
```
Replay upper excess in units 1e-80:
23091414712644730200469252503063893203832283757208261
Tail upper <4.619e-28, propagated interval uncertainty <3.079e-64. The phase was obtained by balancing the truncated seam contact: alpha=(sum_{t=1}^N q_t(1/2+floor(t alpha_guess)))/(sum t q_t) in its finite Farey cell. The certified inequality checks the literal rational phase and does not rely on this selection procedure being globally optimal.
