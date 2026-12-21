# Certified extrema for the leading Collatz escape profile

**Finite interval certificate for the continuous model.** Let A(u)=F(u)/(2u) for 1/2≤u≤1, the leading coefficient on the ray b=2^(−m)u, where F is the stationary height CDF. The [dyadic escape theorem](erdos-collatz-small-wall-leading-dyadic-escape-profile.md) and [second-order result](riemann-collatz-small-wall-logarithmic-second-order.md) concern this same coefficient. Its minimum and maximum satisfy
```
0.141228 ≤ min A ≤ 0.141534,
0.145260 ≤ max A ≤ 0.145563.
```
In particular the ratio of largest to smallest is between **1.0263 and 1.0307**. This sharpens the [structural 1.2% lower bound](https://github.com/eliottcassidy2000/abstract-structures/blob/c43f4d7f105b15d727fab210375e10086270105c/abstract-concepts/collatz-dyadic-escape-profile-quantified-oscillation.md) without Monte Carlo or any assumption about regularity of a stationary density. The two witnessed phases are 1525/2048 for the maximum lower bound and 1/2 for the minimum upper bound; they are not claimed to be exact extremizers.

## Enclose the CDF rather than sample its trajectory

For all x≥0, stationarity is the order-preserving identity F(x)=[F(2x)+F((2x−1)/3)]/2, with F identically zero on x≤0. Store lower and upper rational bounds on a dyadic height grid: unit step 1/2048 below 1 and 2048 steps per octave up through the single cap H=2^40. At each update, round both input heights downward for the lower table and upward for the upper table. This is safe by monotonicity of the true CDF even if the current numeric bound table is not monotone. Store all probabilities in units of 2^(−40), rounding the averages down or up as appropriate.

For x>H use lower 1−11/2^20 and upper 1. Indeed the affine half-moment inequality from a zero start is E[√X']≤ρ(1/2) E[√X]+1/(2√2), where ρ(1/2)=(1+√3)/(2√2)<0.967; consequently the limiting stationary half-moment is less than 11 by the monotone affine series construction. Markov's inequality supplies the lower CDF bound for every x>H. Initialize with 0 and 1 (both zero at zero). Each iteration encloses the *actual stationary law* by induction. No claim of convergence to the true CDF is needed for the finite result.

On each intervening phase cell [u,v], monotonicity gives F(u)/(2v)≤A(w)≤F(v)/(2u) throughout. Exact rational cross-products verify the two witnesses and all 1024 phase cells. This uses the kind of one-sided error ledger found in [the fixed Brier clock projection](erdos-obstinate-third-target-projected-doubling-capacity.md), with two envelopes rather than a single pooled approximation.

## Replay

```js
function enclose(D,J,rounds){
 const Q=2**40, X=Array.from({length:D},(_,i)=>i);
 for(let k=0;k<J;k++)for(let j=D;j<2*D;j++)X.push(j*2**k);
 X.push(D*2**J);let n=X.length;
 function cuts(a,b){if(a<=0)return [-1,-1];let L=0,H=n;while(H-L>1){let m=(L+H)>>1;if(b*X[m]<=a)L=m;else H=m;}if(b*X[L]===a)return [L,L];if(H===n)return [n,n];return [L,H];}
 const lo1=new Int32Array(n),lo2=lo1.slice(),hi1=lo1.slice(),hi2=lo1.slice();
 for(let i=0;i<n;i++){[lo1[i],hi1[i]]=cuts(2*X[i],1);[lo2[i],hi2[i]]=cuts(2*X[i]-D,3);}
 let lo=new Float64Array(n+1),hi=lo.slice().fill(Q),nl=lo.slice(),nh=hi.slice();hi[0]=nh[0]=0;
 let cap=Math.floor(Q-11*Q/2**(J/2));if(J%2)throw Error('even height');
 lo[n]=nl[n]=cap;
 for(let r=0;r<rounds;r++){
  for(let i=1;i<n;i++){
   nl[i]=Math.floor(((lo1[i]<0?0:lo[lo1[i]])+(lo2[i]<0?0:lo[lo2[i]]))/2);
   nh[i]=Math.ceil(((hi1[i]<0?0:hi[hi1[i]])+(hi2[i]<0?0:hi[hi2[i]]))/2);
  }
  [lo,nl]=[nl,lo];[hi,nh]=[nh,hi];
 }
 let maxLo=0,minHi=1,xmax,xmin,maxHi=0,minLo=1;
 for(let i=D/2;i<D;i++){let l=lo[i]*D/(2*Q*X[i]),h=hi[i]*D/(2*Q*X[i]);if(l>maxLo){maxLo=l;xmax=i;}if(h<minHi){minHi=h;xmin=i;}
 maxHi=Math.max(maxHi,hi[i+1]*D/(2*Q*X[i]));minLo=Math.min(minLo,lo[i]*D/(2*Q*X[i+1]));
 }
 console.log({D,J,n,rounds,xmax,xmin,maxLo,minHi,maxHi,minLo,ratio:maxLo/minHi});
 return {D,J,n,rounds,xmax,xmin,lo,hi,X,Q,maxLo,minHi,maxHi,minLo};
}
const d=enclose(2048,40,3000),{Q,D,lo,hi,X}=d;
const ge=(v,x,L)=>BigInt(v)*2048n*1000000n >= BigInt(L)*2n*BigInt(Q)*BigInt(x);
const le=(v,x,U)=>BigInt(v)*2048n*1000000n <= BigInt(U)*2n*BigInt(Q)*BigInt(x);
if(d.n!==83969||!ge(lo[1525],X[1525],145260)||!le(hi[1024],X[1024],141534))throw Error("interior witnesses");
for(let i=D/2;i<D;i++){
 if(!ge(lo[i],X[i+1],141228)||!le(hi[i+1],X[i],145563))throw Error("phase interval "+i);
}
console.log("all exact interval bounds checked");
```
