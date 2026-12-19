# The two Rule 126 collar amplitudes have a strict phase order

Let H(r) be the crossing-minus-panel mass of the centered interval of radius r. In the [exact boundary-scaling note](https://github.com/eliottcassidy2000/math/blob/40b605545a676d3e1d4a12560ad608a8f611a767/research/rule126-central-symmetric-collar-maximal-and-opening-laws.md), H opens from zero at radius 1/8 and closes to zero at 1/2. Both amplitudes are log-periodic with exponent η=log₂ρ, ρ=(3+√17)/2. They are **not** the same phase profile after normalizing the dyadic prefactors. In fact

    H(1/8+ε) ≥ ρ H(1/2−ε)              for 0≤ε≤1/32,

with equality exactly at ε=0 and ε=2^(−k) for k≥5. The strict comparison holds at every other phase.

## A signed terminal for the difference

Write X=(I+Π)(C−P) for the symmetric signed terminal. Its columns l at physical prefix 000 and r at 01011 are fixed under digits 0 and 1, respectively. Reflect r to read distance inward from the edge of the latter cell. For ε=t/32 the difference displayed above is ρ^(−5) times the cumulative signed mass at t of the terminal

    D = Πr + ρl.

Indeed H(1/8+ε) is the mass of the length-ε tail in 01011 and H(1/2−ε) is the negative mass of the length-ε initial interval. The latter is measured inside 00000, whose terminal is still l. The full D mass is zero, and digit 0 fixes D. Thus its cumulative value at t≤1/2 is 1/ρ times its value at 2t. It suffices to prove positivity on 1/2<t<1.

The terminal on bin 100 is componentwise nonnegative and positive on both anchor states. Every subinterval there has positive mass, and the cumulative at 1/2 is zero. On bins 101, 110 and 1110 the upper bound for the suffix signed mass is strictly negative. For this last calculation take the terminal of all later bins plus the componentwise positive part of the current terminal, then pair with the Perron row. This dominates every suffix through the bin. Finally, after 111, appending each extra 1 adds a fixed componentwise nonpositive terminal (in real quadratic values). Any remainder of the high edge lies in a bin of the form 1^j0, j≥3: after scaling to that bin its suffix is bounded above by the tested 1110 suffix. So every proper cumulative cut in (1/2,1) is positive. Scaling down by the initial 0's gives precisely the claimed equality phases.

## Consequence for smoothed amplitudes

Let R=|X−1/2| denote the radial variable, in each marginal separately. Compare two signed Laplace observables:

    J_in(s) = E_cross exp(−s(R−1/8)_+) − E_panel exp(−s(R−1/8)_+),
    J_out(s) = E_panel exp(−s(1/2−R)) − E_cross exp(−s(1/2−R)).

Integration by parts expresses them as integrals of s exp(−sε) against the inner and outer H profiles, on their respective finite intervals. The same kernel calculation as in [the outer log-periodic moment proof](https://github.com/eliottcassidy2000/math/blob/9161626139fb997051004d0daf0bc265f342670a/research/euler-rule126-even-moment-log-periodic-asymptotic.md) yields a periodic leading coefficient after multiplying each by s^η. At *every* phase the inner limiting coefficient is strictly larger than ρ times the outer one: the normalized pointwise difference is nonnegative and strictly positive off the dyadic cut set, and the Laplace kernel is strictly positive. The continuous periodic difference therefore even has a positive minimum. Thus one can distinguish the two boundary phases by smoothed measurements, although both leading exponents and the dyadic prefactor-normalizations agree.

## Exact check

Use the Perron setup in [the limit calculation](https://github.com/eliottcassidy2000/math/blob/8db407e0181bb320db801e5160e7ad45837aa19a/research/rule126-bottleneck-column-transport-certified-limit.md) up to but excluding `let U=[cross]`, then append this. In `ev` a factor of two clears the denominator of ρ.

~~~js
{
const pp=[0,5,6,7,8,1,2,3,4,15,16,13,14,11,12,9,10];
const X=cross.map((c,i)=>c-panel[i]+cross[pp[i]]-panel[pp[i]]);
const apply=(x,s)=>[...s].reduce((v,d)=>T(v,+d),x),l=apply(X,"000"),r=apply(X,"01011");
const P0=pp.map(i=>r[i]),P1=l;
const sub=(u,v)=>u.map((x,i)=>x-v[i]),add=(u,v)=>u.map((x,i)=>x+v[i]);
const sg=(a,b)=>sign([2n*a+3n*b,b]);
const ev=(a,b)=>{const p=sum(a),q=sum(b);return [2n*p[0]+3n*q[0]+17n*q[1],2n*p[1]+q[0]+3n*q[1]];};
if(sign(ev(P0,P1))!==0||String(T(P0,0))!==String(P0)||String(T(P1,0))!==String(P1))
 throw Error("half scale");
const z=apply(P0,"100"),w=apply(P1,"100");
if(z.some((x,i)=>sg(x,w[i])<0)||sg(z[1],w[1])<=0||sg(z[5],w[5])<=0)
 throw Error("positive bin");
const a=apply(P0,"111"),b=apply(P1,"111"),d=sub(T(a,1),a),e=sub(T(b,1),b);
if(String(T(d,1))!==String(d)||String(T(e,1))!==String(e)||d.some((x,i)=>sg(x,e[i])>0))
 throw Error("negative drift");
const TT=w=>E.map(row=>row.reduce((n,[,j])=>n+w[j],0n));
function get(s,x){let q=x.map(()=>0n),w=x;for(const d of s){const b=+d;q=b?TT(q):add(TT(q),T(w,1));w=T(w,b);}return [q,w];}
for(const s of ["101","110","1110"]){
 const [a,b]=get(s,P0),[q,r]=get(s,P1),ok=b.map((x,i)=>sg(x,r[i])>0?1n:0n);
 const z=ev(add(a,b.map((x,i)=>x*ok[i])),add(q,r.map((x,i)=>x*ok[i])));
 if(sign(z)>=0)throw Error("suffix sign");
}
}

~~~

The comparison is for the Rule 126 continuum laws, not the Rule 30 center column.
