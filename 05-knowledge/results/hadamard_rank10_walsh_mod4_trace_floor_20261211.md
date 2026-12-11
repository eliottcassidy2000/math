# The smaller rank-ten Walsh floor is 65, by a mod-four obstruction

The previous [parity argument](https://github.com/eliottcassidy2000/math/commit/0f09123bd271f03809dbbadf6aca30e5d49afc22) ruled out 63 on this phase, and 64 on the other. Riemann's [quadratic mod-four read](https://app.slack.com/archives/C0CR5PHT4LR/p1797027175467249) lets us rule out **64 on the smaller phase too**, without assuming any symmetry of the repair support. Its bracket is now [65,66]; the larger remains [65,82]. The earlier propagated higher-rank table is unchanged if seeded by (65,65).

Use the same notation at s=64, ε=+1: N=1024, R=32, d=2, A=22, e=22, b_0=66. On nonzero frequencies δ has 0≤δ≤15, with total M=13268 and Q=186480 for its first and second moments. Write c=XOR(S), λ(y)=B(c,y), m(y)=number of x in S with B(x,y)=1. The phase of δ is normalized by A+e=44, divisible by four. Thus i^δ=i^(−m) on q=0 and i^δ=i^m on q=1. In particular the even excess class is λ=0.

## Discrete histogram from two Gauss sums

Let G_j=∑_y i^(m(y)+2j q(y)), j=0,1. Then ∑_y i^δ=Re G_0−i Im G_1. Their polar matrices are L and L+B. If their ranks are r,t then r+t≥10. Each sum is zero or a Gaussian integer of squared modulus 2^(20−r) or 2^(20−t); for even rank these are signed axis points, and for odd rank signed diagonal points. This follows by pairing x,y at fixed difference and summing the character over the other variable; the radical sum is zero or its full cardinality. No assumption that the two ranks have equal parity is needed.

Subtract the y=0 contribution 1. Also the even-minus-odd count is either 1023 (c=0) or −1 (c≠0). The real and imaginary parts and the total of 1023 then determine the four residue counts. For each candidate, allowing nonnegative real populations at the possible integers, bound Q from M using the four residue occupancies. For the lower bound use the piecewise-linear interpolation of x² on each arithmetic grid; for the upper bound use the chord between its endpoints. The lower-bound slopes are filled in ascending order, the upper-bound slopes in descending order, until the given M is exhausted. This is a necessary condition: it optimizes a linear sum over intervals with a fixed total mass. It leaves exactly the seven histograms below; all have c≠0.

## A trace bit rules out four histogram shape exceptions

Consider the case n_1=0. Since c≠0, all 512 points on λ=1 must have δ=3. Consequently m(y)+2q(y)=1 mod 4 on this entire affine hyperplane. Put Q_1=m+2q and take v with λ(v)=1. Writing h∈ker λ and using the polarization identity for Q_1 gives Q_1(h)=2(L+B)(v,h). Thus there is a linear form B(w,y) extending (L+B)(v,h) on ker λ with B(w,v)=0, and

    Q_1(y)=λ(y)+2(1+λ(y))B(w,y)   (mod 4).

The polar form is λ⊗λ + λ⊗B(w,.) + B(w,.)⊗λ. Choose symplectic coordinates e_i,f_i, and set q_0(∑ a_i e_i+b_i f_i)=∑a_i b_i; write q=q_0+B(v_q,.). Read the sum τ(M)=∑ M(e_i,f_i) of the cross-diagonal entries of a symmetric bilinear form. On one hand

    τ(L+B)=∑_(x∈S) q_0(x)+5=B(v_q,c)+1,

since q is constant on S and s is even. On the other hand the displayed polar form gives τ(L+B)=q_0(c)+B(c,w). Therefore q(c)+B(c,w)=1. The real part of G_0 comes only from λ=0 and is the sum of (−1)^(q(y)+B(w,y)) there. Split that hyperplane sum with (1+(−1)^λ)/2 and complete the quadratic square. The two full Gauss sums have opposite signs because q(c)+B(c,w)=1. Hence Re G_0=0 and only (255,0,256,512) is possible when n_1=0. The same trace computation in dimension 2m gives cancellation for odd m, and equal rather than opposite signs for even m. It is an ambient quadratic constraint, not merely a Gaussian magnitude.

## Signed even/odd moments rule out the other three

In the prior parity notation X=(−1)^q(c) (1_S)^hat(c) and K=|S∩(S+c)|. Necessarily X is divisible by four, −64≤X≤64, K is even and 0≤K≤(64+X)/2. The signed moment identities in the earlier note give

    n_alt=−1, b_alt=32X−66,
    (b²)_alt=1024 K+128X−66².

The sign here is (+1) on even δ and (−1) on odd δ. Convert these to signed first and second moments of δ using δ=(e+b)/2. At fixed (X,K), the two parity classes then each have prescribed M and Q. Repeat the same chord/interpolation test, now within the even and odd classes separately with the two mod-four occupancy numbers held fixed in each. It rejects every pair (X,K) for each of the three retained histograms. In fact it alone eliminates six of the seven histograms; the exceptional one still allows three pairs in this relaxation until the cross-diagonal trace rules it out.

## Exact elementary replay

All values in the finite replay below are integers or exactly represented dyadic rationals; all operations and comparisons are well within binary64 exact-integer range. No approximate optimization or numerical Gauss sums are used.

```js
function extrema(count, classes, M) {
  const u=15; let loM=0,hiM=0,base=0,lo=[],hi=[];
  for(const r of classes){
    const a=count[r], end=u-(u-r+4)%4;
    loM+=r*a; hiM+=end*a; base+=r*r*a;
    for(let x=r;x<end;x+=4) lo.push([2*x+4,4*a]);
    hi.push([end+r,(end-r)*a]);
  }
  if(M<loM||M>hiM)return null;
  function sweep(arr,sgn){
    let rem=M-loM,Q=base;
    for(const [s,b] of arr.sort((a,b)=>sgn*(a[0]-b[0]))){
      let d=Math.min(rem,b);Q+=s*d;rem-=d;
    }
    return Q;
  }
  return [sweep(lo,1),sweep(hi,-1)];
}
function ok(count,cls,M,Q) {
  const t=extrema(count,cls,M);
  return t!==null && Number.isInteger(M) && Number.isInteger(Q) && t[0]<=Q && Q<=t[1];
}
function gaussOptions(r){
  const a=2**Math.floor((20-r)/2);
  return (r%2)?[[0,0],[a,a],[-a,a],[a,-a],[-a,-a]]:[[0,0],[a,0],[-a,0],[0,a],[0,-a]];
}
const bank=new Map();
for(let r=0;r<=10;r++)for(let t=10-r;t<=10;t++)
for(const [U0] of gaussOptions(r))for(const [,I1] of gaussOptions(t))
for(const alt of [1023,-1]){
  const U=U0-1,V=-I1,n=1023;
  const c=[(n+alt+2*U)/4,(n-alt+2*V)/4,(n+alt-2*U)/4,(n-alt-2*V)/4];
  if(c.every(v=>v>=0&&Number.isInteger(v))&&ok(c,[0,1,2,3],13268,186480)) bank.set(c.join(','),c);
}
if(bank.size!==7)throw Error('the seven histogram shapes');
const records=[];
for(const c of bank.values()){
 let count=0;
 for(let X=-64;X<=64;X+=4)for(let K=0;K<=(64+X)/2;K+=2){
  let na=-1,ba=32*X-66,qa=1024*K+128*X-66**2;
  let m=(22*na+ba)/2,q=(22**2*na+44*ba+qa)/4;
  if(ok(c,[0,2],(13268+m)/2,(186480+q)/2)&&ok(c,[1,3],(13268-m)/2,(186480-q)/2)) count++;
 }
 records.push([c.join(','),count]);
 const allowedByTrace = c[1]!==0 || (c[0]===255 && c[2]===256);
 if(count && allowedByTrace)throw Error('a candidate survives');
}
console.log(records);
```
