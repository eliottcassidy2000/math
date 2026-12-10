# Erdős #7: the shallow branch needs a prime square through 17

**PROVED, conditional.** Let \(Q\) be the least common multiple of a finite distinct odd cover with moduli greater than one. If \(v_3(Q)\le2\) and \(v_5(Q)\le1\), then
\[
p^2\mid Q\quad\text{for some }p\in\{7,11,13,17\}.
\]
There is no upper bound on the count or depths of the other primes. This sharpens the [square-through-19 certificate](erdos7_forced_early_square_shallow_erdos_20261210.md); in particular, the branch with all four exponents \(\le1\) used in the [22 literal forced-modulus test](erdos7_forced_literal_moduli_capped_seed_erdos_20261210.md) is empty. The broader three-prime-capped literal result is not superseded. Unrestricted [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7) remains open.

## 1. Freeze one low-board profile for every stage

Normalize the \(9\times5\) seed and let \(S\) be its low survivor board, with uniform probability. Use the thresholds \(0.28,0.33,0.34,0.40\) at the previous breakpoints \(25,100,2000\) through \(Y=300000\), then \(1/2\). Suppose 7, 11, 13 and 17 are capped at depth one.

At any stage and comparison vector, let \(L\) be the unit-capped low load (one constant and one cylinder in each of the five nonconstant tiers). For a fixed placement, the hinge sums at integer thresholds \(0,\ldots,6\) determine the hinge between the integers. With a singleton cap at 45, placing it at a maximum-load site before adding that cap maximizes all these hinges. Enumerating the 169 normalized boards, each board can use **one** of two bounding profiles at *every* stage:

* A: the profile \((42,25,11,5,2,1,0)/17\);
* B: the maximum of the two profiles \((37,21,10,5,2,1,0)/16\) and \((38,22,8,4,1,0,0)/16\), interpolated per profile before taking the maximum.

The replay checks pointwise domination at every integer knot for each placement by A or by a single one of the two B profiles. A board qualifies if all its placements obey the same A/B choice. Assigning A whenever possible gives 101 A boards and 68 B boards. The integer probability/moment recursion from the capped-stage proof, now with those profiles kept separate, gives upper bounds
\[
T_A=1.000345119277303705656464,\qquad
T_B=0.967179258799865485330382.
\]
Thus only profile A requires an improvement. The unrestricted per-stage choice between A and B gives a strictly worse estimate.

## 2. The 7-layer loss and the later uplift must use the same board

At the genuine first stage \(p=7\), the coverage fraction above a low site \(s\) is at most \(L_s/7\), where \(L_s\) counts the actual low cylinders of the six possible 7-rules, including the constant tier. Missing rules may simply be padded for the upper bound; this does not change any actual probability. Choose the upper load with the constant tier included and call \(s\) cold if \(L_s=1\). At a cold site the actual 7-fiber cover has fraction at most \(1/7<\delta_7=7/25\). Its distorted density relative to uniform is then at most \(1/(1-1/7)=7/6\), because the covered part gets zero weight. At any other point we still have the uniform cap \(25/18\). This is the smaller fiber density from the standard [distortion formula and convex comparison](https://arxiv.org/html/2611.15110v1#S2), used here conditionally on \(s\).

Freeze \(s\) before applying the scalar comparison at a later \(p>7\). The other comparison exponents \(T_q\), \(q\ne7\), have the same independent laws for every \(s\). For the Bernoulli comparison exponent \(T_7\), take probability \(1/6\) at cold sites and \(25/126\) elsewhere. The smaller cap is valid at every subsequent stage because the distortion preserves preceding joint marginals. In particular, no independence between the *actual* low site and actual 7-digit is asserted.

Fix the other exponent vector, and let \(Z\) be its earlier divisor count times the (possibly capped) geometric sum at \(p\). In the comparison, the hypothetical load is \(B(s)+T_7 U(s)\), where each of \(B,U\) uses the per-tier cap \(Z\): select whether the earlier divisor contains 7 or not. We may artificially raise both constant tiers to \(Z\) to bound the hinge from above, so \(B,U\ge Z\) pointwise. Write \(\Phi(x)=(x-\delta_p)_+\). The actual comparison expectation at a cold site is the uniform-\(25/126\) comparison **minus**
\[
 \frac{2}{63}[\Phi(B+U)-\Phi(B)]
 \ \ge\ \frac{2}{63}\{(2Z-\delta_p)_+-(Z-\delta_p)_+\}.
\]
More precisely the subtraction uses the artificially enlarged loads on both sides, so no lower bound on the original rule load is needed. The uniform comparison over \(S\) is bounded by the fixed profile formula: \(B\) has caps \(Z\); \(B+U\) has caps \(2Z\). This recovers the previous profile loss with a uniform 7-Bernoulli law, from which the cold-site correction subtracts a valid positive amount.

Over later primes below 4000 the exact downward-rounded sum of
\[
 c_p\,\mathbf E\{(2Z-\delta_p)_+-(Z-\delta_p)_+\}
\]
is at least \(0.089321156901910422161167\), computed omitting 7 from the history. All other contributions are nonnegative. Thus the correction is at least \(7/2500\) times the cold fraction of \(S\). Even if some later primes are absent, this comparison remains valid: at each *allowed* prime include the cold correction, and when adding a missing stage to get the full-prime hostile bound, use a nonnegative **corrected** upper bound. For clarity, the corrected per-stage expression before reducing to the displayed cold minimum is monotone under including more comparison factors other than 7: for all fixed \(s\) the upper hinge is increasing in nonnegative load. Equivalently the relaxed profile term minus the scalar cold correction is monotone in \(Z\): each profile has slope in the \(Z\)-variable at least 1 whenever \(Z\ge\delta_p\), and at least 2 in the doubled branch when \(2Z\ge\delta_p\); the derivatives of the subtracted baseline increments are no larger than the corresponding weighted contributions. An explicit monotonicity verification follows below.

## 3. Joint geometry and exact total

Enumerating low placements of the 7-layer, including **all** final singleton positions, certifies
\[
 \frac{\sum_{s\in S}(25L_s-49)_+}{126|S|}
 -\frac{7}{2500}\frac{\#\{s:L_s=1\}}{|S|}
 \ \le\ \frac{17}{126}-\frac{21}{42500}.
\]
The first term is an upper bound for the actual stage-7 loss. The uncorrected profile A stage-7 value is exactly \(17/126\). Replace that value by the coupled bound above. The resulting certified bounds are \(0.999851001630244882127053\) for A and less than \(0.967180\) for B. Both are less than one, contradicting coverage.

To verify prime enlargement in the corrected bound without relying on derivative heuristics, write \(F(Z)=\max_L \mathbf E_S(ZL-\delta_p)_+\) for the relaxed fixed-profile envelope, and \(\phi(Z)=(Z-\delta_p)_+\). Every listed profile is a finite load distribution supported on \(L\ge1\). Thus \(F(Z)\) and \(F(Z)-\phi(Z)\) are nonnegative and nondecreasing; for the second assertion each individual profile minus \(\phi\) is nondecreasing, and taking a maximum preserves it. Write \(\theta=25/126\) and \(\kappa\le2/63\) for the cold-fraction coefficient. Then the corrected envelope is
\[
 (1-\theta)F(Z)+(\theta-\kappa)F(2Z)
 +\kappa[F(2Z)-\phi(2Z)+\phi(Z)].
\]
Its coefficients are nonnegative, so it is itself nonnegative and nondecreasing. Adding permitted earlier primes increases \(Z\) in stochastic order; adding stages adds nonnegative bounds. This justifies applying the lower correction to the same all-primes comparison sum as the upper estimate.

## Exact replay

The probability recursion is the capped comparison with upward moment rounding and downward kept-state rounding. At \(Y=300000\) its Rosser tail uses \(\ell=10\) as in the literal-modulus certificate. The diagnostic sum for the cold correction rounds down instead. Run in Node.js:

```js
const sites=Array.from({length:45},(_,i)=>[Math.floor(i/5),i%5]);
const masks=new Map();
for(let A=-1;A<3;A++)for(let B=0;B<(A<0?1:5);B++)
for(let C=-1;C<9;C++)for(let D=0;D<(C<0?1:5);D++){
 const S=sites.filter(([r,c])=>r%3!==0&&r!==1&&c!==0&&!(r%3===A&&c===B)&&!(r===C&&c===D));
 masks.set(JSON.stringify(S),S);
}
const ha=[42,25,11,5,2,1,0], hb=[[37,21,10,5,2,1,0],[38,22,8,4,1,0,0]];
if(masks.size!==169)throw Error('seed masks');
const dominate=(j,n,S,h)=>S.some(g=>h.every((v,i)=>v*n<=g[i]*j));
let nA=0,nB=0;
for(const S of masks.values()){
 const n=S.length;let canA=true,canB=true;
 for(let a=0;a<3;a++)for(let b=0;b<9;b++)for(let c=0;c<5;c++)
 for(let d=0;d<3;d++)for(let e=0;e<5;e++){
  const f=S.map(([r,u])=>1+ +(r%3===a)+ +(r===b)+ +(u===c)+ +(r%3===d&&u===e));
  const t=f.indexOf(Math.max(...f)); f[t]++;
  const h=Array(7).fill(0);for(const x of f)for(let j=0;j<x;j++)h[j]+=x-j;
  canA&&=dominate(n,17,[ha],h);canB&&=dominate(n,16,hb,h);
  f[t]--;
  // For the cold charge, every singleton position must be considered.
  const f0=f.reduce((x,y)=>x+Math.max(25*y-49,0),0), n0=f.filter(y=>y===1).length;
  for(let i=0;i<n;i++){
   const y=f[i],num=f0+Math.max(25*(y+1)-49,0)-Math.max(25*y-49,0),cold=n0- +(y===1);
   // num/(126*n) - (7/2500)*cold/n <= 17/126 - 21/42500.
   if ((2500*num-882*cold)*17 > n*(17*42500-126*21))throw Error('cold correction');
  }
 }
 if(!canA&&!canB)throw Error('no fixed profile');
 if(canA)nA++;else nB++;
}
console.log({nA,nB});
const Y=300000, M=512, E=7, W=10n**24n;
const composite=new Uint8Array(Y+1), primes=[];
for(let x=2;x<=Y;x++) if(!composite[x]){
 primes.push(x);
 if(x*x<=Y)for(let j=x*x;j<=Y;j+=x)composite[j]=1;
}
if(primes.length!==25997)throw Error('prime sieve');
const b=BigInt(primes.length-1);
if(11n**10n>=b*4n**10n)throw Error('log lower bound');
const cd=(n,d)=>(n+d-1n)/d;
function run(missingPrime, capped, schedule, lines, lowerOnly=false){
 let V=new Map([[1,W]]), m1=W,m3=W,total=0n,diag=0n;
 for(const pp of primes) if(pp>=7&&pp!==missingPrime){
  if(lowerOnly&&pp>=4000)break;
  const p=BigInt(pp), h=BigInt(schedule(pp)), c=1000n-h;
  const s=p-1n, K=capped[pp]??0, P=K?p**BigInt(K):1n;
  const aZ=K?(P-1n)/s:1n,bZ=K?P:s;
  let keep1=0n,keep3=0n,score=0n,dd=0n;
  for(const [r,w] of V){
   const x=BigInt(r);keep1+=x*w;keep3+=x*x*x*w;
   let top=0n;
   for(const [a,l,u] of lines){const v=u*(1000n*a*x*aZ-l*h*bZ);if(v>top)top=v;}
   score+=w*top; if(lowerOnly){const X=1000n*x*aZ,Y=h*bZ,F=2n*X-Y,G=X-Y;dd+=w*((F>0n?F:0n)-(G>0n?G:0n));}
  }
  if(keep1>m1||keep3>m3)throw Error('moment bounds');
  const first=cd((m1-keep1)*42000n*aZ,17n*c*bZ);
  const third=cd((m3-keep3)*80n*1000000000n*aZ**3n,27n*c*h*h*bZ**3n);
  diag+=dd/(c*bZ);
  total+=cd(score,272n*c*bZ)+(first<third?first:third);
  const L=K||E, B=BigInt(K||E+1), den=c*p**B;
  const w=[(c*p-1000n)*p**(B-1n)];
  for(let e=1;e<=L;e++)w.push(K===e?1000n:1000n*s*p**(B-BigInt(e)-1n));
  const N=new Map();
  for(const [r,v] of V)for(let e=0;e<=L;e++){
   const j=r*(e+1);if(j<=M)N.set(j,(N.get(j)??0n)+v*w[e]);
  }
  V=new Map();
  for(const [j,v] of N)if(v>=den)V.set(j,v/den);
  if(K){let t1=0n,t3=0n; for(let j=1n;j<=BigInt(K);j++){const w=p**(BigInt(K)-j);t1+=w;t3+=(3n*j*j+3n*j+1n)*w;}
  m1=cd(m1*(den+1000n*t1),den);m3=cd(m3*(den+1000n*t3),den);}
  else {m1=cd(m1*(c*s+1000n),c*s);m3=cd(m3*(c*s**3n+1000n*(7n*p*p-2n*p+1n)),c*s**3n);}
 }
 if(lowerOnly)return diag;
 const tail=cd(640n*m3,27n*b*b*100n*8n);

 return [missingPrime,total.toString(),tail.toString(),(total+tail).toString()];
}

const toLines=(n,hs)=>hs.flatMap(h=>h.slice(0,-1).map((v,i)=>{
 const slope=v-h[i+1];
 return [BigInt(v+i*slope),BigInt(slope),BigInt(272/n)];
}));
const hA=toLines(17,[ha]),hB=toLines(16,hb);
const sch=p=>p<25?280:p<100?330:p<2000?340:400;
const caps={7:1,11:1,13:1,17:1};
const A=BigInt(run(0,caps,sch,hA)[3]),B=BigInt(run(0,caps,sch,hB)[3]);
const D=run(7,caps,sch,hA,true);
if(A!==1000345119277303705656464n||B!==967179258799865485330382n)throw Error('fixed profile bounds');
if(D!==89321156901910422161167n||5000n*D<441n*W)throw Error('cold benefit');
const corrected=A-(21n*W)/42500n;
if(corrected>=W||B>=W)throw Error('branch not excluded');
console.log(JSON.stringify([D,A,B,corrected].map(String)));

```

## Transfer ledger

Anchor: the shallow cap bound, now with the same fixed low-board type and a local 7-fiber correction. Niche: the [Berggren parity audit](../../04-computation/experiments/berggren_sieve_parity_20261026/audit_thm4808/REPORT.md) distinguishes a coarse readout from an omitted depth mark. Wildcard: the growing Legendre torsion readings and nonunit patches suggested paying only for the portion whose fiber can really be inflated. Neither topic contributes an external arithmetic estimate to the proof. A remaining question is how to keep comparable site-dependent gains when 7 has depth two or the 3/5 seed has extra digits.
