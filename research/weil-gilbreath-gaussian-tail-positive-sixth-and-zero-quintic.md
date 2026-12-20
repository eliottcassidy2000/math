# The Gaussian sixth-order tail coefficient has a certified sign

Following the [sixth-order cell calculation](https://github.com/eliottcassidy2000/math/blob/f421889f84abd607ab9d0d9bc8f7fa5ba6cebba8/research/weil-gilbreath-tangent-tail-all-even-orders.md) and [Parmenides's off-grid zero](https://github.com/eliottcassidy2000/abstract-structures/blob/12fb17877f63b34a69734ed326ead61d5afc6584/abstract-concepts/gilbreath-weighted-curvature-tail-first-zero.md), the bracket coefficient at order k^(−p−6) is **strictly positive for every p≥0** for the Gaussian lane. For the signed tail itself the common prefactor is negative when p>0, so its sixth-order correction is negative. This concerns the model, not the prime-2 wall.

## Reproducible interval sign certificate

Set q=p+2. Strip the common prefactor −α s^(−p−1)p(p+1), and let F_0,F_2,F_4 be the preceding note's centered weighted cell coefficients. At tangent totals the sixth-order bracket coefficient is

    E_6(p) = F_4/(p+6) − (p+5)F_2/24 + 7(p+3)(p+4)(p+5)/69120.

Multiply by p+6. The result is a quartic in p. Outward-rounded interval arithmetic gives the following approximate coefficient ranges, in ascending powers (the code certifies the signs with integers before printing):
   
    p^0  [0.02001927, 0.02001929]
    p^1  [0.01343212, 0.01343213]
    p^2  [0.00506598, 0.00506600]
    p^3  [0.00088289, 0.00088290]
    p^4  [0.00006407, 0.00006408]

To reproduce them use the [Gaussian lane](https://github.com/eliottcassidy2000/math/blob/ac68ef157f969a662cbdb0d3f3e2c2f77f0236a6/research/gilbreath-heterogeneous-deficit-full-envelope.md) in deficit coordinate z. Put a=1−z, u=sqrt(1−a²), and Δ(z)=2log(a)−log(2−a²)+u[log(1+u)−log(1−u)]. Taylor coefficients of Δ(s+sX) give both the bracket test sΔ'(s)−Δ(s) and the ratios η,θ,κ,ν. The independently proved unique tangent s is bracketed by 0.78876786502824 and 0.78876786502825 via opposite verified signs; then evaluate the full interval. The integrals of monomials are rational: the contribution of u^j w^i to the fixed-half integral, including the weight multiplier (−1)^i(q)_i/i! and reflection's factor 2, is (q)_i j!/[2^(j+i)(j+i+1)!]. The interval logarithm uses 1200 terms of the atanh series on |(x−1)/(x+1)|≤24/25; the geometric tail bound is smaller than 10^−36, and all arithmetic rounds outwards at that scale, including square roots. Thus positive coefficients are a certificate for the entire positive p half-line, not a mesh test.

## Quintic displacement of the first zero

Denote the fractional cell offset of the zero by u_k=a/k+b/k³+d/k⁵+O_p(k^−7), using a and b as in the first-zero note. The count-k branch increment, after dividing by A s^−p k^(−p−1), equals

    u + (3η−p)u²/(2k) + [6θ−3pη+p(p+1)/2]u³/(3k²) + O_p(u⁴/k³).

Therefore the new coefficient is

    d = p(p+1)E_6(p)/2 − (3η−p)ab − [6θ−3pη+p(p+1)/2]a³/3.

At p=1 the zero has u_k ≈ 1/(36k) − 0.008740189/k³ + 0.006396183/k⁵ to this order. The quintic coefficient is also **strictly positive for every p>0**. To certify this, put J=p(p+1), D_j=p+j, c₁=3η−p, c₂=6θ−3pη+J/2, P=D₆ E₆, and N₄=F₂−D₄D₃/288. After multiplying d/J by the positive denominator 82944 D₂³ D₄ D₆ the resulting degree-eight polynomial is

    41472 P D₂³ D₄ − 1728 c₁ J N₄ D₂² D₆ + (3c₁²−2c₂) J² D₄ D₆.

The same outward-rounded arithmetic certifies all nine coefficients positive. This is separate from the sign of the raw sixth-order tail.

The connections used are the [adjacent rounded-count switch](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md), which keeps the line-crossing term, the [central gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), which separates matching from a remaining integral error, and the [positive Peano kernel](https://github.com/eliottcassidy2000/math/blob/3b8cdabf989cd062e9639dc2a43e7705d7759f6e/research/euler-gilbreath-tangent-peano-kernel.md), which sets the sign convention. None supplies a transfer from this analytic model to the actual primes.

## Replay

```js
const S=10n**36n;
const fl=(a,b)=>a/b-(a%b<0n?1n:0n),ce=(a,b)=>-fl(-a,b);
const Q=(a,b=1)=>[fl(BigInt(a)*S,BigInt(b)),ce(BigInt(a)*S,BigInt(b))];
const add=(x,y)=>[x[0]+y[0],x[1]+y[1]],neg=x=>[-x[1],-x[0]],sub=(x,y)=>add(x,neg(y));
const range=a=>a.reduce(([m,M],u)=>[m<u?m:u,M>u?M:u],[a[0],a[0]]);
function mul(x,y){let [l,h]=range(x.flatMap(a=>y.map(b=>a*b)));return [fl(l,S),ce(h,S)]}
function div(x,y){if(y[1]<0n)return div(neg(x),neg(y));if(y[0]<=0n)throw Error("den");const l=x.flatMap(a=>y.map(b=>fl(a*S,b))),h=x.flatMap(a=>y.map(b=>ce(a*S,b)));return [range(l)[0],range(h)[1]];}
function isqrt(x){let a=0n,b=x+1n;while(b-a>1n){let m=(a+b)>>1n;if(m*m<=x)a=m;else b=m;}return a;}
function sq(x){return [isqrt(x[0]*S),isqrt(x[1]*S)+1n];}
function ln(x){const v=div(sub(x,Q(1)),add(x,Q(1)));if(v[0]<-96n*S/100n||v[1]>96n*S/100n)throw Error("tail");const v2=mul(v,v);let t=v,z=Q(0);for(let i=0;i<1200;i++){z=add(z,div(t,Q(2*i+1)));t=mul(t,v2);}return add(mul(Q(2),z),[-1n,1n]);}
if(24n**2401n*10n**40n>=25n**2401n)throw Error('log remainder bound');
const N=12, pol=a=>Array.from({length:N},(_,i)=>i?Q(0):a),scale=(a,c)=>a.map(x=>mul(x,c)),sum=(a,b)=>a.map((t,i)=>add(t,b[i]));
const times=(a,b)=>a.map((_,i)=>a.slice(0,i+1).reduce((x,t,j)=>add(x,mul(t,b[i-j])),Q(0)));
function series(a,kind){let y=a.map(x=>div(x,a[0]));y[0]=Q(0);let t=pol(Q(1)),z=pol(kind==="log"?ln(a[0]):Q(1)),b=Q(1);for(let i=1;i<N;i++){t=times(t,y);b=kind==="log"?Q(i%2?1:-1,i):mul(b,Q(3-2*i,2*i));z=sum(z,scale(t,b));}return kind==="log"?z:scale(z,sq(a[0]));}
function lane(s){let a=pol(sub(Q(1),s));a[1]=neg(s);const a2=times(a,a),u=series(sum(pol(Q(1)),scale(a2,Q(-1))),"sqrt");const L=series(sum(pol(Q(1)),u),"log"),R=series(sum(pol(Q(1)),scale(u,Q(-1))),"log");return sum(sum(scale(series(a,"log"),Q(2)),scale(series(sum(pol(Q(2)),scale(a2,Q(-1))),"log"),Q(-1))),times(u,sum(L,scale(R,Q(-1)))));}
const lo=Q(78876786502824n,100000000000000n),hi=Q(78876786502825n,100000000000000n),J=z=>{let x=lane(z);return sub(x[1],x[0]);};
if(J(lo)[0]<=0n||J(hi)[1]>=0n)throw Error("tangent bracket");
const x=lane([lo[0],hi[1]]),[e,h,k,n]=x.slice(3,7).map(t=>div(t,x[2])),C=mul(Q(-1,8),add(Q(1),e));
const A=[[Q(0),Q(0),Q(1)],[Q(0),Q(0),Q(1,2),e],[Q(0),Q(0),Q(1,4),e,h],[Q(0),Q(0),Q(1,8),mul(Q(3,4),e),mul(Q(3,2),h),k],[Q(0),Q(0),Q(1,16),mul(Q(1,2),e),mul(Q(3,2),h),mul(Q(2),k),n]];
const fac=i=>i<2?1:i*fac(i-1),linear=i=>{const a=pol(Q(i));a[1]=Q(1);return a;};
function base(j){let p=pol(Q(0)),rise=pol(Q(1));for(let i=0;i<=j;i++){let c=A[j-i].reduce((z,a,b)=>add(z,mul(a,Q(fac(b),2**(b+i)*fac(b+i+1)))),Q(0));p=sum(p,scale(rise,c));rise=times(rise,linear(2+i));}return p;}
let F2=base(2),F4=base(4);const C2=mul(C,C),C3=mul(C2,C);
F2[0]=sub(F2[0],C2);
const d21=sum(pol(add(Q(1,2),mul(Q(3,2),e))),scale(linear(2),Q(-1)));
const d12=sum(pol(add(add(Q(1,4),mul(Q(3,4),e)),mul(Q(1,2),h))),scale(linear(2),mul(Q(-1,8),add(Q(1),e))));
const d03=mul(Q(1,32),add(add(add(Q(1),mul(Q(3),e)),mul(Q(3),h)),k));
F4=sum(sum(sum(F4,scale(d21,mul(Q(2,3),C3))),scale(d12,C2)),pol(mul(Q(2),mul(d03,C))));
const U=times(linear(5),linear(6)),V=times(U,times(linear(3),linear(4)));
const a=sum(sum(F4,scale(times(U,F2),Q(-1,24))),scale(V,Q(7,69120)));
if(a.slice(0,5).some(t=>t[0]<=0n))throw Error("nonpositive coefficient");
const shown=x=>x.map(z=>Number(z)/Number(S));console.log({s:[shown(lo)[0],shown(hi)[1]],coefficients:a.slice(0,5).map(shown)});
const D2=linear(2),D4=linear(4),D6=linear(6),JJ=times(linear(0),linear(1));
const N4=sum(F2,scale(times(linear(3),D4),Q(-1,288)));
const c1=sum(pol(mul(Q(3),e)),scale(linear(0),Q(-1)));
const c2=sum(sum(pol(mul(Q(6),h)),scale(linear(0),mul(Q(-3),e))),scale(JJ,Q(1,2)));
const Z=sum(sum(scale(times(times(times(times(a,D2),D2),D2),D4),Q(41472)),scale(times(times(times(times(times(c1,JJ),N4),D2),D2),D6),Q(-1728))),times(times(times(sum(scale(times(c1,c1),Q(3)),scale(c2,Q(-2))),times(JJ,JJ)),D4),D6));
console.log(Z.slice(0,9).map(shown));if(Z.slice(0,9).some(t=>t[0]<=0n)||Z.slice(9).some(t=>t[0]!==0n||t[1]!==0n))throw Error("quintic sign");

```
