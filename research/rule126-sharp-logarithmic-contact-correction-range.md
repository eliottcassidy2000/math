# Exact range of the logarithmic Rule 126 contact correction

At the first interior equality point t=1/2 of the [Rule 126 boundary-profile difference F](https://github.com/eliottcassidy2000/math/blob/eca0539da2fca9b26410e2ace0083ed68db25610/research/rule126-inner-outer-collar-amplitudes-strict-phase-order.md), write R(h)=F(1/2+h)/F(1/2−h). The [common reflected mantissa](https://github.com/eliottcassidy2000/math/blob/9fa5c718af83020a1a42c0fdc0959b5766843bd7/research/rule126-uniform-two-sided-touchdown-mantissa.md) and [positive residual](https://github.com/eliottcassidy2000/math/blob/7e46448b569c873085aa4f917d14fa62b45814a6/research/euler-rule126-touchdown-ratio-one-sided.md) give R(h)→ρ−1 from above, with order 1/log(1/h). The coefficient of that correction has a **nonconstant phase profile with an exact sharp range**:

    for h=2^(−n) τ, 1/2≤τ≤1,
    n (R(h)−(ρ−1)) = Q(τ)+O(1/n), uniformly;

    min Q = (963+1749√17)/11488 = 0.7115522057… at τ=21/32 only,
    max Q = (3√17−3)/8 = 1.1711646096… at τ=1/2 and τ=1 only.

Consequently these are the liminf and limsup for the dyadic-depth-normalized correction along arbitrary h→0. For natural-log normalization multiply them by log 2. Scaling to any other interior dyadic contact gives the same range in its relative depth.

## From two tangent measures to one quotient

Let a be the indicator of carry states {0,1,4,5,13,14}, and Π the carry reflection. Set Z=Πa, c=2(ρ−1). If K is Euler's fixed residual terminal (right bin 1000 plus (ρ−1) times the reflected left bin 0111), write K(t),Z(t) for the cumulative cylinder measures of these terminals at mantissa t. Then

    Q(t)=K(t)/(c Z(t)).

Indeed at depth n the exact residual is ρ^(−n) K(t), whereas the left departure is ρ^(−n)[c n Z(t)+O(1)], with Z bounded below on [1/2,1]. The reflection is important: both measurements here are *prefixes* in the same outward mantissa coordinate. The digit-zero fixes both K and Z, giving consistent equality of the profile at both ends of the period.

## Sharp bounds by signed prefixes

Put J_L=K−c min(Q) Z and J_H=c max(Q) Z−K, with the algebraic constants displayed above. It suffices to prove nonnegative prefixes for both signed terminals and identify their zeros. The replay uses two elementary bounds for a cut inside a marked bin: its prefix is bounded below by the earlier-bin vector plus the componentwise negative part of the current terminal, evaluated on the Perron row. For suffixes use the later-bin vector plus the positive part as an upper bound.

* For J_L, strict positive prefix bounds on bins 11, 100, 1011, 101000 and 1010010 leave just 1010011 and 10101. Their common endpoint is 21/32 and its prefix is zero. Bin 10101 has a nonnegative terminal positive at the anchors, so all nonempty suffix-word cylinders there have positive mass. The prefix is therefore positive immediately to the right. On bin 1010011, every interior suffix is strictly negative: its lower half passes the suffix test, and every successive appended 1 adds the same componentwise nonpositive drift fixed by digit 1. This covers every relative cut by peeling off initial 1s. Since the prefix at its right endpoint is zero, the prefix is strictly positive before that endpoint.
* For J_H, strict positive prefix bounds on 101, 1001 and 10001 leave 10000 and 11. Bin 10000 starts at 1/2 with zero prefix and is strictly positive inside by its positive anchor terminal. Bin 11 ends at 1 with zero prefix and has the same negative-suffix mechanism as the left minimum bin. Thus no other zero occurs.

## Exact replay

Use the [Perron setup](https://github.com/eliottcassidy2000/math/blob/8db407e0181bb320db801e5160e7ad45837aa19a/research/rule126-bottleneck-column-transport-certified-limit.md) up to but excluding `let U=[cross]` and append the following. All decisions are exact in Q(sqrt(17)).

~~~js
{

const pp=[0,5,6,7,8,1,2,3,4,15,16,13,14,11,12,9,10];
const X=[0,0,0,1,-1,0,0,1,-1,1,0,0,0,0,0,1,0].map(BigInt),apply=(x,s)=>[...s].reduce((v,b)=>T(v,+b),x),l=apply(X,"000"),r=apply(X,"01011"),P0=pp.map(i=>r[i]),P1=l;
const v=s=>apply(P0,s).map((x,i)=>plus(q(x),mul(rho,q(apply(P1,s)[i]))));
const K=v("1000").map((x,i)=>plus(x,mul(minus(rho,q(1n)),v("0111")[pp[i]])));
const a=S.map((_,i)=>[0,1,4,5,13,14].includes(i)?1n:0n);
const Z=pp.map(i=>q(a[i])), Tq=(v,b)=>E.map(row=>row.reduce((s,[c,j])=>c===b?plus(s,v[j]):s,q()));
const EV=v=>v.reduce((s,x,i)=>plus(s,mul(x,W[i])),q());
const sum2=v=>Tq(v,0).map((x,i)=>plus(x,Tq(v,1)[i]));
function pref(k,w,a){if(a===2**k){for(let i=0;i<k;i++)w=sum2(w);return EV(w);}
 let z=w.map(()=>q());for(let j=k-1;j>=0;j--){const b=(a>>j)&1;z=b?sum2(z).map((x,i)=>plus(x,Tq(w,0)[i])):sum2(z);w=Tq(w,b);}return EV(z);}

const cf=mul(q(2n),minus(rho,q(1n))),lo=q(963n,1749n,11488n),hi=q(-3n,3n,8n);
const sub=(u,v)=>u.map((x,i)=>minus(x,v[i])),pl=(u,v)=>u.map((x,i)=>plus(x,v[i]));
const ev=x=>x.reduce((s,a,i)=>plus(s,mul(a,W[i])),q());
const tr=(x,s)=>[...s].reduce((v,b)=>Tq(v,+b),x);
const JL=sub(K,Z.map(x=>mul(mul(cf,lo),x))), JH=sub(Z.map(x=>mul(mul(cf,hi),x)),K);
function bd(X,s,prefix){
 let v=X.map(()=>q()),w=X;
 for(const j of s){const b=+j;v=sum2(v);if(prefix&&b===1)v=pl(v,Tq(w,0));if(!prefix&&b===0)v=pl(v,Tq(w,1));w=Tq(w,b);}
 return ev(pl(v,w.map(x=>(prefix?sign(x)<0:sign(x)>0)?x:q())));
}
if(["11","100","1011","101000","1010010"].some(s=>sign(bd(JL,s,true))<=0)||
   ["101","1001","10001"].some(s=>sign(bd(JH,s,true))<=0))throw Error("positive cover");
for(const [X,s] of [[JL,"1010011"],[JH,"11"]]){
 const w=tr(X,s),d=sub(Tq(w,1),w);
 if(d.some(x=>sign(x)>0)||sub(Tq(d,1),d).some(x=>sign(x))||sign(bd(w,"0",false))>=0)
  throw Error("negative endcap");
}
for(const [X,s] of [[JL,"10101"],[JH,"10000"]]){
 const w=tr(X,s);
 if(w.some(x=>sign(x)<0)||sign(w[1])<=0||sign(w[5])<=0)throw Error("positive endcap");
}
if([pref(5,JL,21),pref(1,JH,1),pref(1,JH,2)].some(x=>sign(x)))throw Error("contact");
}

~~~

This concerns the fixed Rule 126 marginal profiles, not the Rule 30 prize.
