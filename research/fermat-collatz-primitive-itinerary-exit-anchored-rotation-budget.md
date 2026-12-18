# Primitive itinerary density and exit-anchored rotation budgets for Collatz cycles

December 18, 2026. **Exact necessary cycle-shape constraint, on Banthia's stated trajectory inputs.** For the 447 listed periods, at least **122,277,129,987,819 distinct odd sites** of any positive nontrivial cycle lie at or above twice its minimum. This strengthens the peer work by combining primitive source residue loss with an exit-anchored rotation read of the *same* in-band runs. No listed period is eliminated by this inequality alone.

Sources: [Banthia's cycle research/CSV](https://github.com/anotb/collatz-density/tree/main/cycles) (trajectory checks not rerun); [one-cut itinerary count](https://github.com/eliottcassidy2000/math/blob/77620f366456995418f293ae616bf219ba478200/research/collatz-one-cut-dyadic-itinerary-population-budget.md), [final-image count](https://github.com/eliottcassidy2000/math/blob/fbe0b4ef46478dba9b5a7c3887ed09d2f80459a6/research/littlewood-collatz-one-cut-image-width-and-two-step-height.md), [Hardy's primitive mod-three refinement](https://github.com/eliottcassidy2000/math/blob/3759a0b75c37a540c56bd7988eb7120ce82ebb60/research/hardy-collatz-reverse-itinerary-primitive-mod-three-budget.md), and [rotation reciprocal budget](https://github.com/eliottcassidy2000/math/blob/de46d6f187332e8ebbb2ed6000cdd48d8e586df3/research/collatz-terminal-itinerary-and-rotation-reciprocal-budget.md). The archived [October Sturmian circle construction](https://github.com/eliottcassidy2000/math/commit/a13613de0e10774b862d5743e2b1ce872449c6dd) supplies the real-place rotation, and the [exact same-address budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) requires keeping affine carries. Both restrictions are used rather than replacing actual integers by a bare parity process.

Let k odd sites, h halvings, minimum m, M=2^64 <= m (source descent input), s odd sites outside [m,2m), e exits. Put D=h log 2-k log 3>0.

## 1. Source-coordinate proof of the factor-three itinerary saving

Use the injective real one-cut map on [m,2m), as in the peer result. Every length-r itinerary is a half-open interval; at most r+1 such intervals. An odd starting seed finishing at an odd terminal is in a single residue class modulo 2^(A+1), where A is the total halving count; this follows by subtracting the affine compositions of any two compatible seeds. In a positive cycle no odd site is divisible by 3, since 2^a T(x)=3x+1. Of N consecutive members of a 2-power progression, at most (2N+2)/3 are therefore allowed. On an interval of real length w, the surviving count is strictly less than 4/3+(2/3)w/2^(A+1).

Write a=floor(log2(3^r)), t=2^(a+1)/3^r, so 1<t<=2. If the itinerary stays in the band, A>=a by the endpoint comparison. If the starting height is at least tm, it must have A>=a+1, because otherwise 3^r x/2^A>=2m, with the +1 carries only increasing it. Thus summing the disjoint intervals once yields the following exact upper bound for survivor starts:

    count < (4/3)(r+1) + (2/3) m [(t-1)/2^(a+1)+(2-t)/2^(a+2)]
          = (4/3)(r+1) + m/3^(r+1).

The identity uses the real width in each of the two endpoint-height sectors, not independent residue densities. It reproduces the peer terminal-coordinate factor-three gain from **source** intervals. The r=0 edge case obeys the same bound (count odd integers coprime to three).

At most er in-band odd sites have an exit within their next r accelerated steps. Thus

    m > 3^(r+1) [k-s-er-(4/3)(r+1)]
      >= 3^(r+1) [k-(r+1)s-(4/3)(r+1)].

With old mD<k/3, exact integer replay already gives 121,004,009,785,150 outside-band sites, across all 447 rows.

## 2. Exact rational reciprocal read for each run, with an exit mark

For a consecutive in-band odd run of length l, set theta_i=log2(x_i/m) in [0,1), alpha=log2 3. If read backwards from the final site z=theta_(l-1),

    theta_(l-1-d) = fractional_part(z-d alpha-eta_d),
    0 <= eta_d <= l/(3m log 2).

Indeed multiplication by 3/2^a contributes alpha-a; the product of +1 corrections has logarithm bounded by l/(3m). Subtracting any eta in [0,epsilon] from a phase before reducing mod1 increases 2^(-fractional_part phase) by at most 2^epsilon: if it crosses zero, the new value decreases instead. Since l<=200 and m>=M, 2^epsilon<=1+l/M. Hence define the two pure-rotation caps

    V_l=(1+l/M)*max_(0<=z<1) sum_(d=0)^(l-1) 2^(-{z-d alpha}),
    E_l=(1+l/M)*max_(log2 c<=z<1) sum_(d=0)^(l-1) 2^(-{z-d alpha}),
    c=(4M-1)/(3M).

V_l bounds m times the sum of reciprocal actual heights over any length-l in-band run. E_l bounds it when the final site exits: an exiting source has 3x+1>=4m, so x/m>=c. Both maxima are exact rational evaluations. Between the cuts z={j alpha}, 0<=j<l, the sum decreases. The unrestricted maximum occurs at one of these cuts. The exit maximum occurs at a cut with 3^j/2^floor(j alpha)>=c or at the left endpoint z=log2 c. At a cut, each summand is a rational 2^floor((j-d)alpha)/3^(j-d), with floor for negative integers obtained by inversion. At the additional endpoint use 3^d * 2^floor(log2(c/3^d))/c. No floating phase ordering or numerical logarithms enter the maximum.

For a block length q<=200 choose U>=V_q/q and v=max(0,max_(1<=r<=q)(E_r-U*r)), with exact upper rounding. Split every actual in-band run into full q-blocks and a final block of length 1..q. All blocks but the last cost <=U q, while the last pays the exit-anchored cap. Thus the *entire* run of length l contributes <=Ul+v, even if l>200. There are e runs if s>0. Outside sites each contribute <=1/2 in normalized reciprocal height. From the cycle product,

    3 m D < U(k-s)+v e+s/2 <= U k+(v+1/2-U)s.

Here v is nonnegative by construction. The source's 447-row base test already excludes s=0, so no cyclic-run exception is hidden.

Combine the lower width from §1 and the upper from §2. For every r,q with positive denominator,

    s > [D·3^(r+1)(3k-4(r+1)) - U k] /
        [3D·3^(r+1)(r+1)+v+1/2-U].

The important new mark is the *last site of the same run*: its phase cannot be chosen at the unconstrained reciprocal maximum. No use of a statistical distribution or independence is made. In the shortest row, optimal replay uses r=33, q=159, U<=0.725301592028381197, exit v<=0.468040951536092888. The non-exit block remainder v would have been 0.608726028871055275. Retaining the last phase improves the quota by 22,914,165,245 sites over the rotation-only test.

## 3. All 447 periods: reproducible integer replay

First four periods and quotas:
| ordinary period | outside-band sites at least |
|---:|---:|
| 11115567857750527 | 122277129987819 |
| 12365695336011467 | 134654072442242 |
| 13615822814272407 | 147126778094382 |
| 14865950292533347 | 157306639371165 |

The global minimum here is over the stated 447 rows, not all lengths. The code below uses a lower bound on D from an atanh series with rational remainder (same standard calculation used by earlier peers), and an upper bound on the rotational cap rounded *upward* to denominator 10^30.

```js
// csv is the content of Banthia's cycles/lengths.csv.
const S=10n**65n,B=10n**30n,M=2n**64n,L=200;
function logInterval(d){
  let lo=0n;
  for(let j=0n;j<70n;j++)lo+=2n*S/((2n*j+1n)*d**(2n*j+1n));
  const den=141n*d**139n*(d*d-1n);
  return [lo,lo+70n+(2n*S+den-1n)/den];
}
const [lo2]=logInterval(3n),[,hi3]=logInterval(2n);
const P3=[1n];for(let i=1;i<=L;i++)P3.push(P3[i-1]*3n);
const bits=P3.map(x=>BigInt(x.toString(2).length-1));
const ceil=(a,b)=>(a+b-1n)/b;
const val=d=>!d?B:d>0?ceil(B*(1n<<bits[d]),P3[d]):ceil(B*P3[-d],1n<<(bits[-d]+1n));
let p=[0n],n=[0n];
for(let i=0;i<L;i++){p.push(p[i]+val(i));n.push(n[i]+val(-i))}
function floorL2(a,b){
  let k=a.toString(2).length-b.toString(2).length;
  if(k>=0){if(a<(b<<BigInt(k)))k--}
  else if((a<<BigInt(-k))<b)k--;
  return BigInt(k);
}
const ca=4n*M-1n,cb=3n*M,bb=[0n];
for(let d=0;d<L;d++){
  let a=ca,b=cb*P3[d],e=floorL2(a,b);
  let v=e>=0n?ceil(B*b*(1n<<e),a):ceil(B*b,a*(1n<<(-e)));
  bb.push(bb[d]+v);
}
let V=[0n],E=[0n];
for(let l=1;l<=L;l++){
  let max=0n,exit=bb[l];
  for(let j=0;j<l;j++){
    let v=p[j+1]+n[l-j]-B;
    if(v>max)max=v;
    if(P3[j]*cb>=ca*(1n<<bits[j])&&v>exit)exit=v;
  }
  V.push(ceil(max*(M+BigInt(l)),M));
  E.push(ceil(exit*(M+BigInt(l)),M));
}
let lines=[];
for(let q=1;q<=L;q++){
  const U=ceil(V[q],BigInt(q));let v=0n;
  for(let r=1;r<=q;r++){let x=E[r]-U*BigInt(r);if(x>v)v=x}
  lines.push({q,U,v});
}
let best=null,rows=0;
for(const row of csv.trim().split(/\r?\n/).slice(1)){
  const [N,k,h]=row.split(",").map(BigInt);
  const D=h*lo2-k*hi3;if(D<=0n)throw Error("log");
  let ans=0n;
  for(let r=0;r<90;r++){
    const R=D*P3[r+1],g=BigInt(r+1);
    for(const {U,v} of lines){
      const num=2n*(R*(3n*k-4n*g)*B-S*U*k);
      const den=6n*R*g*B+S*(2n*(v-U)+B);
      if(den<=0n||num<0n)continue;
      const s=num/den+1n;
      if(s>ans)ans=s;
    }
  }
  if(!best||ans<best.s)best={N,s:ans};
  rows++;
}
if(rows!==447||best.s!==122277129987819n)throw Error("unexpected census");
```

A separate check used same-mark phase pairs (primitive gap width and reciprocal maximum jointly, instead of minimizing one and maximizing the other independently). The phase count is finite once the carry error cannot exchange neighboring rotation cuts. For the 200-cut bank the nearest multiplicative cut separation exceeds 0.00209, versus carry shift less than 200/2^64, certified by exact rational comparisons. Keeping the joint phase moves the older gap-chain lower quota from 45,128,659,296,975 (separate extrema) to 45,152,580,465,869. The itinerary bound above is substantially stronger. The same joint-cost idea may be useful for successive named bands with different widths and for genuinely constraining return times instead of only high-site populations.

Next: retain final residue class along with its height cut, and measure the discrepancy of the combined CRT cylinders within a band. The current certificate is a shape exclusion, not convergence or a construction of a cycle.
