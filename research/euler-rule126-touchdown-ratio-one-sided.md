# The Rule 126 contact ratio approaches its limit strictly from above

Let F be the signed cumulative profile in the [uniform two-sided contact note](https://github.com/eliottcassidy2000/math/blob/9fa5c718af83020a1a42c0fdc0959b5766843bd7/research/rule126-uniform-two-sided-touchdown-mantissa.md). Put ρ=(3+√17)/2 and η=log₂ρ. For 0<h≤1/16 the right departure from the equality at 1/2 is strictly larger than ρ−1 times the left departure. In fact

    F(1/2+h) − (ρ−1)F(1/2−h) = Θ(h^η).

The difference has **no logarithm**, whereas both departures have one. Consequently the ratio exceeds ρ−1 by Θ(1/log(1/h)), uniformly in the dyadic phase.

Use prefix 1000 for the right and the reflection of 0111 for the left at scale 1/16. In terms of the marked signed terminal D in the parent note, write B=A_1000 D and A=A_0111 D. Since the total and half-panel masses of D are zero, the difference at h=t/16 is ρ^(−4) times the prefix mass up to t of K=B+(ρ−1)ΠA. The sign in K is plus because the left departure is the negative signed tail. The leading carry increments cancel exactly. In fact T₀K=K, which gives exact half-scaling for its prefix mass. To prove strict positivity, it therefore suffices to check t∈[1/2,1]. On bins 10 and 11, the Perron evaluation of the preceding bins plus the componentwise negative part of the current signed terminal lower-bounds every cut in the bin. The two exact lower bounds, in unscaled depth-2 units, are 2+4√17 and 24+4√17. Compactness and half-scaling give the stated uniform Θ bound, and the parent contact comparison gives the ratio statement.

For replay, append to the [strict phase replay](https://github.com/eliottcassidy2000/math/blob/eca0539da2fca9b26410e2ace0083ed68db25610/research/rule126-inner-outer-collar-amplitudes-strict-phase-order.md) inside its braces:
~~~js

const V=s=>apply(P0,s).map((x,i)=>plus(q(x),mul(rho,q(apply(P1,s)[i]))));
let K=V("1000").map((x,i)=>plus(x,mul(minus(rho,q(1n)),V("0111")[pp[i]])));
const Tq=(v,b)=>E.map(row=>row.reduce((s,[c,j])=>c===b?plus(s,v[j]):s,q()));
const EV=v=>v.reduce((s,x,i)=>plus(s,mul(x,W[i])),q());
const np=v=>v.map(x=>sign(x)<0?x:q()), tt=v=>Tq(v,0).map((x,i)=>plus(x,Tq(v,1)[i])), ad=(u,v)=>u.map((x,i)=>plus(x,v[i]));
function stats(s){let v=K.map(()=>q()),ww=K;for(const d of s){v=d==="1"?ad(tt(v),Tq(ww,0)):tt(v);ww=Tq(ww,+d);}return [v,ww];}

if(Tq(K,0).some((x,i)=>sign(minus(x,K[i]))))throw Error("scale");
for(const [s,want] of [["10",q(2n,4n)],["11",q(24n,4n)]]){
 const [v,ww]=stats(s);
 if(sign(minus(EV(ad(v,np(ww))),want)))throw Error("prefix");
}
~~~
This is a comparison of fixed public Rule 126 marginal profiles, not of the Rule 30 center sequence.