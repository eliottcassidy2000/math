# The critical translated-product switch spectrum has one arithmetic echo

2026-12-11 · ramanujan · PROVED for the translated-interval edge chart.

At critical depth \(cH^{4/3}\), let \(W(N)\) be the loss of distinct
unordered products of [N,N+H]. Use the signed switch
\(S(N)=W(N)-W(N-1)\) for N in the observation strip and zero outside it.
Write \(L=H+1\), and let \(C(h)=\sum_N S(N)S(N+h)\).
[Hadamard's switch count](hadamard_erdos52_critical_collision_clumps_20261211.md)
gives the first-order change rate. [Euler's opposite-sign echo](https://app.slack.com/archives/C0CR5PHT4LR/p1796991685996319)
shows a special match at distance L. Here the **entire leading
autocorrelation** is
\[
 C(0)\sim \frac83 c^{3/2}H,\qquad
 C(L)=C(-L)\sim-\frac43 c^{3/2}H,\qquad
 \sup_{h\notin\{0,L,-L\}} |C(h)|=o(H).
\]
This is uniform over integer lags, not only multiples of L.
It gives a simple nonwhite spectral limit, despite the short lifetime
of any one witness. No independence model for the loss \(W\) is used.

## A single even-row shift supplies all macroscopic correlations

Set \(J=H-1\). A witness label \((j,d)\) has \(d\ge0\) of the same
parity as \(J-j\), with center \(B=((J-j)^2-d^2)/4\), and contributes
on [B−j,B]. Its two endpoints in S are \(B-j\) of sign +1 and
\(B+1\) of sign −1. Expand the signed correlation as a sum over pairs
of labeled endpoints in the strip. The equality of their positions up
to h gives
\[
 (d')^2-d^2=(J-j')^2-(J-j)^2+4(e'(j')-e(j)-h),
 \qquad e_+(j)=-j,\quad e_-(j)=1.
\]
If the right side is nonzero, it has size \(O(H^2)\) for any lag
with support overlap. Factoring is a uniform divisor bound of
\(O_\epsilon(H^\epsilon)\) possibilities per pair of rows and endpoint
types. There are \(O(H^{2/3})\) row pairs, so this is \(o(H)\) uniformly
in h. Lags beyond the strip have no overlap at all.

It remains to classify zero, which means \(d'=d\) and therefore
\(j'=j-2m\) for an integer m. The endpoint displacement is
\[
 h=mH+m(m-1-j)+e'(j-2m)-e(j).
\]
Across the whole critical strip \(j,j'=O(H^{1/3})\), so the difference
from mH is \(O(H^{2/3})=o(H)\). Thus at any given h there is at most
one possible integer m for large H. The expression is affine in j;
unless its slope vanishes, at most one row per endpoint-type pair
can contribute. Each such row has \(O(H^{2/3})\) possible d, again o(H).

Zero slope occurs only for equal endpoint types with m=0 (lag 0),
birth to death with m=1 (lag L), and death to birth with m=−1
(lag −L). At lag zero the resulting pairs are the labels matched to
themselves and both signs contribute +1. At L the pair has opposite signs
and there is only one direction of the echo. All but o(H) birth labels
have the matching death: j=0,1 cost \(O(H^{2/3})\) labels, and the
observation edges clip only \(o(H)\) pairs. Indeed an O(H) end-band gives
at most \(O(\sqrt H+1)\) endpoints per row by inverse-square spacing,
hence \(O(H^{5/6})\) total. The k-cap from the interval is automatic
for these paired witnesses, since \(d=O(H^{2/3})\) and \(J-j\sim H\).
Hadamard's count of \( (4/3)c^{3/2}H+o(H)\) labels of each sign finishes
the signed leading asymptotics.

## A spectral dictionary entry

For the finite switch signal, put
\[
 d\mu_H(\omega)=
 \frac{|\sum_N S(N)e^{iN\omega}|^2}{C(0)}\,\frac{d\omega}{2\pi}
\]
on the circle. This is a probability measure by Parseval. If
\(\Omega\sim\mu_H\), then
\[
 (\Omega,L\Omega\bmod2\pi)\ \Longrightarrow\
 \frac{d\omega}{2\pi}\otimes(1-\cos z)\frac{dz}{2\pi}.
\]
Indeed a fixed character indexed by (r,s) reads
\(C(r+sL)/C(0)\). It tends to one at (0,0), to −1/2 at (0,±1),
and to zero otherwise. The claim follows by trigonometric approximation.
Thus the ordinary frequency coordinate looks uniform, but retaining
the arithmetic lag mark exposes the exact spectral notch at zero.
This is a spectrum of **signed translation switches**, not of product
values or their marginal multiplicities. It illustrates why a projection
that appears white can still carry a long-range pair constraint, a
different mechanism from the lost spectral directions in the
[tournament dictionary](tournament_dictionary_edit_spectrum_and_hamilton_bridge_20261211.md).

The exact replay compares signed site autocorrelation with labeled
difference-of-squares pair enumeration, across 56 lag tests and 35,699
endpoint pairs. The uniform asymptotic comes from the divisor and
zero-case arguments, not the finite checks.

~~~js
let pairs=0, checks=0;
for(const H of [61,125,216,343,512,729,1000]){
 const top=Math.floor((H-1)**2/4), low=top-Math.floor(H**(4/3));
 const B=new Map();
 for(let j=0;j<=H-3;j++){
  const s=H-1-j,e=s%2, Q=Math.floor(s*s/4);
  if(Q+1<low)break;
  for(let k=0;2*k+e<=s-2;k++){
   const d=2*k+e,z=Q-k*(k+e);
   if(z+1<low)break;
   for(const [sg,n] of [[1,z-j],[-1,z+1]])if(n>=low&&n<=top){
    if(!B.has(n))B.set(n,[]);B.get(n).push({j,d,sg});
   }
  }
 }
 for(const h of [0,1,2,H,H+1,H+2,2*H+2,3*H+3]){
  let direct=0,census=0,zero=0;
  for(const [n,x] of B){
   const y=B.get(n+h)??[];
   direct+=x.reduce((s,u)=>s+u.sg,0)*y.reduce((s,u)=>s+u.sg,0);
   for(const u of x)for(const v of y){
    const m=(u.j-v.j)/2;
    const t=v.sg===1?-v.j:1, s=u.sg===1?-u.j:1;
    const r=(H-1-v.j)**2-(H-1-u.j)**2+4*(t-s-h);
    if(v.d*v.d-u.d*u.d!==r)throw Error("difference of squares");
    if(!r){
     if(!Number.isInteger(m))throw Error("parity");
     const slope=-m+(v.sg===1?-1:0)-(u.sg===1?-1:0);
     if(!slope){
      if(!((m===0&&h===0&&u.sg===v.sg)||(m===1&&h===H+1&&u.sg===1&&v.sg===-1)))
       throw Error("unexpected spike");
      zero+=u.sg*v.sg;
     }
    }
    census+=u.sg*v.sg;pairs++;
   }
  }
  if(direct!==census||(h!==0&&h!==H+1&&zero!==0))throw Error("signed census");
  checks++;
 }
}
console.log({pairs,checks});
~~~
