# The critical Haar starting-phase amplitude is nonconstant

The [critical fixed-start coefficient](https://github.com/eliottcassidy2000/math/commit/1854e6886f8a6fc131a84a09fe0f85762879092b) and [exact moving-start dilation](https://app.slack.com/archives/C0CR5PHT4LR/p1796974990412089?thread_ts=1796970664.415489&cid=C0CR5PHT4LR) give a continuous log₄-periodic amplitude in the small real start. That amplitude is genuinely nonconstant. The proof is a positivity test on an exact first-letter recurrence, with a rational interval certificate. It concerns the conditioned Haar word, not a fixed integer ROOT.

Let C(y) be any positive scalar multiple of the critical fixed-start coefficient, extended by zero to y≤0. Let z be the critical clock pole, r=x_*z², q₂=(1−r)/(1+z), q₃=zq₂, and α=−log r/log 4. Under the critical tilt the length probabilities obey q_(l+2)=r q_l. The affine map for length l is y↦(2^(l−1)y−1)/3. First-letter conditioning therefore gives the harmonic equation
```
C(y)=Σ_(l≥2) q_l C((2^(l−1)y−1)/3).
```
For rigor this can first be done at deterministic letter time n. The coefficient there is proportional to the critical literal-clock coefficient by the cited theorem. The killed-walk survival upper bound, using floor −max(0,log(3y)), bounds the probability times √n by a constant times 1+log_+ y. This is summable after the first-letter split because the new log start grows at most linearly in l and q_l decays geometrically. Dominated convergence gives the equation.

Substitute y/4 and separate lengths 2 and 3. The rest shifts back to the same equation at y. This yields
```
C(y) = [C(y/4) − q₂ C((y−2)/6) − q₃ C((y−1)/3)] / r.
```
All three arguments are smaller than y when positive. For y≤1 the last two vanish, giving the exact dilation.

If the starting-phase amplitude were constant, normalize C(1)=1. Dilation then gives C(y)=y^α for the entire interval 0<y≤1. The displayed recurrence uniquely extends those values above one. At y=48 this forced extension lies strictly between −52 and −51, contradicting positivity. The recursion at 48 takes only 39 positive rational argument states including base cases.

## Rational interval certificate

At the crossing the earlier [pole formula](https://github.com/eliottcassidy2000/math/commit/0e182d75dcb634bb8e5e08cada07e6f5028a5b90) gives
```
1+(5−2z−z²)/[(1+z)(z²−1)] = log₂ 6,
r = [3−z²(1+z)]/(2−z).
```
The left expression decreases on the pole range. Below, signed floor/ceiling arithmetic with scale 10³⁰ certifies z in [1.1717184276240, 1.1717184276242]. Logs are reduced to [1,2], then the atanh series through 64 terms has remainder below 10⁻³⁰. For exp, halve to an argument at most one; 72 Taylor terms have remainder below 10⁻³⁰, and repeated squaring restores the scale. Rounding is outward at each step. No floating-point evaluation enters the sign test.

~~~js
const U=10n**30n,F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),C=(a,b)=>-F(-a,b);
const rat=(a,b=1n)=>[F(a*U,b),C(a*U,b)],one=rat(1n),zero=rat(0n);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
const mm=(a,b)=>{const c=a.flatMap(x=>b.map(y=>x*y));let l=c.reduce((x,y)=>x<y?x:y),h=c.reduce((x,y)=>x>y?x:y);return[F(l,U),C(h,U)]};
const div=(a,b)=>{if(b[0]<=0n)throw Error("denominator");return mm(a,[F(U*U,b[1]),C(U*U,b[0])]);};
const times=(a,n)=>mm(a,rat(n));
function centeredLog(a,b){
 let q=rat(a-b,a+b),q2=mm(q,q),z=q,out=zero;
 for(let k=0n;k<64n;k++){out=add(out,div(z,rat(2n*k+1n)));z=mm(z,q2);}
 out=times(out,2n);return [out[0],out[1]+1n];
}
const ln2=centeredLog(2n,1n);
function ln(a,b){let e=0n;while(a<b){a*=2n;e--;}while(a>2n*b){b*=2n;e++;}return add(centeredLog(a,b),times(ln2,e));}
const logI=a=>[ln(a[0],U)[0],ln(a[1],U)[1]];
function ex(x){
 if(x[0]<0n)throw Error("negative argument");
 let k=0;while(x[1]>U){x=div(x,rat(2n));k++;}
 let a=one,s=one;for(let i=1n;i<=72n;i++){a=div(mm(a,x),rat(i));s=add(s,a);}
 s=[s[0],s[1]+1n];while(k--)s=mm(s,s);return s;
}
const Z0=rat(11717184276240n,10n**13n),Z1=rat(11717184276242n,10n**13n),Z=[Z0[0],Z1[1]];
const mu=z=>add(one,div(sub(sub(rat(5n),times(z,2n)),mm(z,z)),mm(add(one,z),sub(mm(z,z),one))));
const log26=div(ln(6n,1n),ln2);
if(mu(Z0)[0]<=log26[1]||mu(Z1)[1]>=log26[0])throw Error("root bracket");
const r=div(sub(rat(3n),mm(mm(Z,Z),add(one,Z))),sub(rat(2n),Z));
const q2=div(sub(one,r),add(one,Z)),q3=mm(Z,q2),alpha=div(neg(logI(r)),times(ln2,2n));
const memo=new Map;
function A(n,d){
 if(n<=0n)return zero;
 const key=n+"/"+d;if(memo.has(key))return memo.get(key);
 let v;
 if(n===d)v=one;
 else if(n<d)v=div(one,ex(neg(mm(alpha,ln(n,d)))));
 else v=div(sub(sub(A(n,4n*d),mm(q2,A(n-2n*d,6n*d))),mm(q3,A(n-d,3n*d))),r);
 memo.set(key,v);return v;
}
const b=A(48n,1n);
if(b[0]<-52n*U||b[1]>-51n*U||memo.size!==39)throw Error(b.map(String));
~~~
