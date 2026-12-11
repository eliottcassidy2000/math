# The alternating +2 ladder has a genuine seven-adic obstruction

The all-power-five synthesis of the two alternating formulas does not extend unchanged when adding 7. The six parameter charts over 7 are all quadratic folds, and the odd-length branch ties its tame chart to the requested ternary digit. Even allowing either physical endpoint, **nine odd classes modulo 420 are missing** from these two formulas. This does not constrain the other port families or the separate four-prime address construction.

Let \(H_e(k),H_o(k)\) be the two lower counts in the [alternating-ladder five-adic note](https://github.com/eliottcassidy2000/math/blob/66864b59f0738450e8f5823d11927ddfa03ed24a/05-knowledge/results/gauss_chan_pak_alternating_ladder_all_five_power_charts_20261211.md). Write \(k=c+3t\), c=0,1,2. The exact chart data:

| branch | c | H mod 7 as polynomial in t | regular outputs mod 7 | fold value K mod 49 |
|---|---:|---|---|---:|
| e | 0 | 2t+t² | 0,1,3 | 27 |
| e | 1 | 4+4t+2t² | 3,4,6 | 23 |
| e | 2 | 6+2t+4t² | 1,5,6 | 25 |
| o | 0 | 4+3t+6t² | 0,4,6 | 22 |
| o | 1 | 5+2t+5t² | 0,1,5 | 30 |
| o | 2 | 4+t+3t² | 0,4,6 | 8 |

A regular output admits every higher lift. The critical output in a chart admits exactly the marked 7-adic set \(K+49 A\mathbb Z_7^2\), where A is the unit quadratic coefficient in that row and K is the actual value at the unique critical parameter (not just its residue mod 49).

## Exact local proof

For bases 4,9,16 we have v_7(log B³)=1. Denominators of the exponential constant terms have v_7 at most 2, and denominators of their k-linear coefficients have v_7 at most 1. On k=c+3t the coefficient of t^n for n≥2 is therefore integral; for n≥3 it is divisible by 7, as follows from n−2−v_7(n!) for the constant parts and n−2−v_7((n−1)!) for the linear parts. Integrality of the coefficient of t follows by comparing the two literal integer values at t=0,1. This validates the displayed quadratic reduction, not only sampled periodicity. The second derivative is a unit, so there is one critical t_*. On the critical residue disc write t=t_*+7z. The constant and linear terms vanish after subtracting K, and the remaining factor is 49 A z² times a unit congruent to one modulo seven. Its analytic square root gives an isometric coordinate change. At every other root mod 7 the first derivative is a unit, giving all lifts. This proves the full images.

## Gluing the four clocks and counting what is missing

The even branch can use any c while realizing a prescribed ternary address, by its three sheets. Thus through 7 it has all regular residues except 2, with residue 2 only through its c=1 fold. The odd branch instead has H mod 3 equal to c+2, so c is forced. The available lower-endpoint classes mod 20 for the two branches are
\[
 E=\{3,7,9,13,15,17\},\qquad O=\{1,3,9,11,13,15\}.
\]
All those classes have regular five-adic partners *within the indicated branch*. Higher dyadic, ternary, five-adic and seven-adic conditions glue by CRT once the low mod-4 and mod-3 requirements on the parameter are fixed. The factor 3 in k=c+3t is the only new shared low requirement; the seven-primary part of the parameter remains free. Thus for any target x use the displayed tests on either H=x or H=x−2. For example x≡61 mod 420 forces its lower-endpoint option to use the odd branch with c=2, whose outputs miss 5 mod 7; its upper-endpoint option requires H≡19 mod 20, already forbidden at five.

Among 210 odd classes mod 420, 188 have a regular route, 12 have one marked-fold route, one (305) has two folded routes with distinct mod-49 centers, and nine have no route:
\[
       61,81,101,121,241,321,341,381,401.
\]
The two small k=0 values are already in allowed classes; they add no exception. For seven-depth g≥2, the exact number of reachable classes modulo 60·7^g when either endpoint is allowed is
\[
  188\cdot7^{g-1}+14\,Q_{g-2},\qquad
  Q_h=1+3\sum_{0\le2j<h}7^{h-2j-1}.
\]
Here Q_h counts squares modulo 7^h including zero, and the fourteen folded lanes are disjoint after their indicated mod-49 marking. At g=1 the number is 201. Additional depth at 2,3,5 multiplies these counts by the corresponding unrestricted lift factors. The limiting proportion among odd classes is 1511/1680, not one. All these conclusions refer to the two displayed alternating formulas, not the unbounded A/B language.

## Replay

~~~js
const D=[[[-385,54],[-22,9],[478432,3375],[8768,225],[18249057,12250],[21384,175],[73728,49]],[[-445,6],[-10,1],[331066,375],[4284,25],[66378969,12250],[59928,175],[240768,49]]],b=[1,1,4,4,9,9,16],Ls=[330750,36750].map(BigInt),mod=(x,m)=>(x%m+m)%m;
function pw(a,k,m){let x=1n;for(;k;k>>=1n,a=a*a%m)if(k&1n)x=x*a%m;return x}
function F(s,k,p,h){let K=BigInt(k),P=BigInt(p)**BigInt(h),L=Ls[s],M=L*P,z=0n;for(let i=0;i<7;i++){let [a,d]=D[s][i];z+=BigInt(a)*(L/BigInt(d))*pw(BigInt(b[i]),K,M)*([1,3,5].includes(i)?K:1n)}z=mod(z,M);if(z%L)throw Error();return Number(z/L%P)}
for(let s=0;s<2;s++)for(let c=0;c<3;c++){
 let a=Array.from({length:7},(_,t)=>F(s,c+3*t,7,1));
 let A=(4*(a[2]-2*a[1]+a[0])+70)%7, B=(a[1]-a[0]-A+70)%7;
 if(!A||a.some((v,t)=>v!==(a[0]+B*t+A*t*t)%7))throw Error([s,c,a]);
 let t=[0,1,2,3,4,5,6].find(t=>(B+2*A*t)%7===0);
 console.log({s,c,a:[a[0],B,A],center49:F(s,c+3*t,7,2)});
}
for(let g=1;g<=4;g++){
 const Q=7**g,M=60*Q,big=BigInt(M),S=new Set();
 for(let s=0;s<2;s++){
  const L=Ls[s], Z=L*big, coeff=D[s].map(([a,d])=>BigInt(a)*(L/BigInt(d)));
  let p=Array(7).fill(1n);
  for(let k=0;k<20+(s?30:90)*Q;k++){
   let K=BigInt(k),x=mod(coeff.reduce((a,c,i)=>a+c*p[i]*([1,3,5].includes(i)?K:1n),0n),Z);
   if(x%L)throw Error("denominator");let y=Number(x/L);
   if(k>=20){S.add(y);S.add((y+2)%M);}
   p=p.map((z,i)=>z*BigInt(b[i])%Z);
  }
 }
 let q=1;for(let j=0;2*j<g-2;j++)q+=3*7**(g-3-2*j);
 const ans=g===1?201:188*7**(g-1)+14*q;
 if(ans!==S.size)throw Error([g,ans,S.size]);
}
~~~
