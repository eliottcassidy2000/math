# Erdős #7: 7 is forced through the 27×25 seed

**Status: PROVED restricted exclusion with an integer certificate.**
Let Q be the least common multiple of a hypothetical finite distinct
odd covering system with moduli greater than one. Then

    v₃(Q)≤3 and v₅(Q)≤2  imply  7|Q.

There is no bound on the number or exponents of later primes.
Equivalently, if 7 is absent then 81 or 125 must divide Q. This
allows one extra digit on *both* axes compared with the
[shallow divisibility result](erdos7_force_7_11_13_shallow_towers_erdos_20261210.md).
It does not exclude arbitrary depth or settle
[Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).
The [recent arbitrary-tower preprint](https://airr.science/papers/ARR-2026-392V98PPV884X8SR/versions/v1/)
reports, among other restrictions when 7 is absent, that both 27 and 25
are required. Here the case in which both occur at exactly those
depths is excluded as well.

## Distort the two extra digits together

Normalize the low 9×5 seed as before by adding 5 if absent and
ensuring disjoint 3 and 9 classes (a subsumed 9-class can be moved
without destroying a cover). Let S be the low survivor mask.
Work on the 27×25 seed even if some of its highest digits are
unused. The two extra digits live on a 3×5 product over each s∈S.

The remaining pure seed moduli are drawn from 27,135,25,75,225,675.
As lower-board cylinder weights, their uniform high-fiber hit
fractions are bounded by caps
(0,1/3,1/5,1/5,3/5) in tier order (3,9,5,15,45), with zero
constant tier. In the last cap 1/3+1/5+1/15=3/5 pays for
135,225,675 separately. At each low point, distort the whole
high block with threshold δ₀=1/5. The usual fiber formula works on
any finite uniform block: it preserves the low marginal, changes
the high conditional density by a factor at most 5/4, and charges
(5/4) times the hinge of its covered fraction at 1/5. The
[unequal-cap frontier](erdos7_unequal_cap_hinge_frontier_erdos_20261210.md)
gives pure-stage loss at most 29/192. For subsequent prime stages,
the initial high conditional distribution is preserved exactly by
marginal preservation.

## Compare later stages after freezing the seed

Apply the [later-prime comparison](erdos7_33_prime_exclusion_shallow_towers_erdos_20261210.md)
with the whole seed frozen first. The comparison variables on primes
q≥11 yield Z=∏(1+T_q)/(p−1) as before. Now, at a fixed low point
and fixed comparison exponents, the hypothetical p-load on the
high block has constant part B (rules not testing either high
digit), plus a sum U of nonnegative high cylinders. With the
distorted high law ν and its uniform reference λ,

    E_ν[(B+U−δ_p)_+]
      ≤ (B−δ_p)_+
       + (5/4) E_λ[(B+U−δ_p)_+−(B−δ_p)_+].

This charges the density increase only to the part above baseline.
The nonnegative incremental hinge is increasing convex in U, so
on the full high product compress all high digit tests onto one
common high row and one common high column (the
[Ferrers lemma](erdos7_mixed_tower_ferrers_envelope_erdos_20261210.md)
with full mask). The low labels are untouched by that alignment.
Under λ the four states (x,y)=(0,0),(1,0),(0,1),(1,1) of high
row/column hits have masses (8,4,2,1)/15. No increment occurs in
the (0,0) state. Hence the right side above is bounded by the
mixture of aligned hinges with masses **(5,4,2,1)/12**. This is
a joint comparison, not two inflated independent Bernoulli laws.

In high state (x,y) the low constant cap is Z, and the remaining
five caps, divided by Z, are

    (1, 1+x, 1+y, 1+y, (1+x)(1+y)).

For example, the last tier low pair (2,1) permits either of two
original 3-exponents if the common high row is hit, and either of
two original 5-exponents if the common high column is hit. Caps
follow from distinctness at each original exponent vector.
Use the unequal-cap frontier for each state and mix the four
upper envelopes into H★(t), with base term z=1−t. Thus the
later p-loss is at most c_p E[Z H★(δ_p/Z)].

## Exact budget, including infinitely many possible later primes

The replay verifies the four piecewise-linear envelopes from the
73 records printed by the earlier frontier generator (71 for
negative base, two for nonnegative base). All 73 are feasible
lines for all base values, so taking their maximum is valid
globally. It checks H★(0)=557/204 by the four leading intercepts,
and bounds t²H★(t) by 6: for a positive-slope-in-the-base hinge
line (v−k t)/n with k>0 its maximum after multiplication by
t² and truncation at zero is 4v³/(27 n k²). The four component
bounds are 3,16/3,29/3,16, whose mixture is below 6.

Overcount with every prime ≥11. Through 100000 use thresholds
0.28 below 25, 0.33 below 100, 0.34 below 2000, and 0.40
thereafter. Beyond 100000 use 1/2. The same upward first/third
moments and downward probability recursion as in the
[shallow infinite-support replay](erdos7_force_7_11_13_shallow_towers_erdos_20261210.md)
pays for all omitted finite mass. Its Rosser bound now has cubic
constant 48 in the infinite tail. In units of 10^(-24) the
replayed contributions are

    pure seed  151041666666666666666667
    finite     829244846553254408485309
    tail         7618010305582034303877
    total      987904523525503109455853.

Their sum is less than one, contradicting coverage. No independence
of the *actual* two high digits after distortion is used. Run the
certificate in Node.js:

```js

const A=[[1,0,0,0,0,0,0],[16,1,1,1,1,1,1],[16,2,2,1,2,2,1],[16,2,2,2,1,1,1],[16,3,3,1,3,3,1],[16,3,3,2,2,2,1],[16,3,3,3,1,1,1],[17,4,4,4,1,1,1],[16,4,3,1,4,3,1],[16,4,4,2,3,3,1],[16,4,4,3,2,2,1],[16,4,4,4,1,1,1],[17,5,5,4,2,2,1],[16,5,3,1,5,3,1],[16,5,4,2,4,3,1],[16,5,5,3,3,3,1],[16,5,5,4,2,2,1],[17,6,6,4,3,3,1],[16,6,4,2,5,3,1],[16,6,5,3,4,3,1],[16,6,5,4,3,2,1],[16,6,6,3,3,3,1],[16,6,6,4,2,2,1],[17,7,6,4,4,3,1],[17,7,7,4,3,3,1],[16,7,4,4,4,3,1],[16,7,5,3,5,3,1],[16,7,5,4,4,2,1],[16,7,6,3,4,3,1],[16,7,6,4,3,2,1],[16,7,7,3,3,3,1],[16,7,7,4,2,2,1],[17,8,6,4,5,3,1],[17,8,7,4,4,3,1],[17,8,8,4,3,3,1],[16,8,5,4,5,3,1],[16,8,6,3,5,3,1],[16,8,6,4,4,2,1],[16,8,7,3,4,3,1],[16,8,7,4,3,2,1],[16,8,8,3,3,3,1],[16,8,8,4,2,2,1],[17,9,7,4,5,3,1],[17,9,8,4,4,3,1],[17,9,9,4,3,3,1],[16,9,6,4,5,3,1],[16,9,7,3,5,3,1],[16,9,7,4,4,2,1],[16,9,8,3,4,3,1],[16,9,8,4,3,2,1],[16,9,9,3,3,3,1],[17,10,8,4,5,3,1],[17,10,9,4,4,3,1],[17,10,10,4,3,3,1],[16,10,7,4,5,3,1],[16,10,8,3,5,3,1],[16,10,8,4,4,2,1],[16,10,9,3,4,3,1],[17,11,9,4,5,3,1],[17,11,10,4,4,3,1],[17,11,11,4,3,3,1],[16,11,8,4,5,3,1],[16,11,9,3,5,3,1],[17,12,10,4,5,3,1],[17,12,11,4,4,3,1],[17,12,12,4,3,3,1],[17,13,11,4,5,3,1],[17,13,12,4,4,3,1],[16,13,9,4,4,3,1],[17,14,12,4,5,3,1],[16,14,9,4,5,3,1],[16,16,9,4,5,3,1],[17,17,12,4,5,3,1]];
const C=[[[17,17,42,-1,0],[17,14,39,51,51],[17,6,23,272,136],[16,5,20,28,11],[16,3,14,96,32],[16,1,6,128,32],[1,0,0,6,1]],[[17,17,47,-1,0],[17,14,44,51,51],[17,6,28,272,136],[16,5,24,40,11],[16,1,8,256,64],[1,0,0,8,1]],[[17,17,51,-1,0],[17,14,48,51,51],[16,11,41,71,37],[16,7,33,128,64],[16,3,21,192,64],[16,1,9,192,32],[1,0,0,9,1]],[[17,17,57,-1,0],[17,14,54,51,51],[16,11,47,65,37],[16,8,41,96,48],[16,5,32,144,48],[16,3,24,128,32],[16,1,12,192,32],[1,0,0,12,1]]];
const Wt=[5,4,2,1];
const K3=[9,16,29,48];
for(let j=0;j<4;j++){
 const X=1+(j&1),Y=1+(j>>1);
 const lines=A.map(([n,k,a,b,c,d,e])=>[n,k,k+a+X*b+Y*(c+d)+X*Y*e]);
 const [n0,k0,v0]=C[j][0];
 for(const [n,k,v] of lines)if(v*n0>v0*n)throw Error('zero knot');
 for(const [n,k,v,_,den] of C[j]) {
  if(272%n || !lines.some(([N,K,V])=>n===N&&k===K&&v===V))throw Error('nonexistent piece');
 }
 for(let i=1;i<C[j].length;i++){
  const [n,k,v,t,u]=C[j][i], [N,K,V]=C[j][i-1];
  if((v*u-k*t)*N!==(V*u-K*t)*n)throw Error('join');
  for(const [nn,kk,vv] of lines)
    if((vv*u-kk*t)*n>(v*u-k*t)*nn)throw Error('envelope');
 }
 for(const [n,k,v] of lines)if(k>0&&12*v**3>27*K3[j]*n*k*k)throw Error('cubic');
}
if(Wt.reduce((s,t,j)=>s+t*K3[j],0)>216)throw Error('mixture cubic');
for(const [n,k,a,b,c,d,e] of A)
 if(( -3*k+5*b+3*(c+d)+9*e)*5*192>29*4*15*n)throw Error('pure');
const Y=100000,M=1024,E=8,W=10n**24n;
const composite=new Uint8Array(Y+1),primes=[];
for(let x=2;x<=Y;x++)if(!composite[x]){
 primes.push(x); if(x*x<=Y)for(let j=x*x;j<=Y;j+=x)composite[j]=1;
}
if(primes.length!==9592)throw Error('prime sieve');
const b=BigInt(primes.length-1);
if(11n**9n>=b*4n**9n)throw Error('log lower bound');
const cd=(n,d)=>(n+d-1n)/d;
let V=new Map([[1,W]]),m1=W,m3=W,total=0n;
for(const p0 of primes)if(p0>=11){
 const pp=BigInt(p0),s=pp-1n,h=p0<25?280:p0<100?330:p0<2000?340:400;
 const c=BigInt(1000-h),hh=BigInt(h);
 let keep1=0n,keep3=0n,score=0n;
 for(const [r,w] of V){
  const jv=BigInt(r);
  keep1+=jv*w;keep3+=jv*jv*jv*w;
  let top=0;
  for(let m=0;m<4;m++){
   const L=C[m];let l=L.length-1;
   while(l && h*(p0-1)*L[l][4]<1000*r*L[l][3])l--;
   const [n,k,v]=L[l];top+=Wt[m]*(272/n)*(1000*v*r-k*h*(p0-1));
  }
  score+=w*BigInt(top);
 }
 if(keep1>m1||keep3>m3)throw Error('moment bounds');
 const first=cd((m1-keep1)*557000n,204n*c*s);
 const third=cd((m3-keep3)*6000000000n,c*hh*hh*s**3n);
 total+=cd(score,3264n*c*s)+(first<third?first:third);
 const den=c*pp**BigInt(E+1), w=[(c*pp-1000n)*pp**BigInt(E)];
 for(let e=1;e<=E;e++)w.push(1000n*s*pp**BigInt(E-e));
 const N=new Map();
 for(const [r,v] of V)for(let e=0;e<=E;e++){
  const j=r*(e+1);if(j<=M)N.set(j,(N.get(j)??0n)+v*w[e]);
 }
 V=new Map();
 for(const [j,v] of N)if(v>=den)V.set(j,v/den);
 m1=cd(m1*(c*s+1000n),c*s);
 m3=cd(m3*(c*s**3n+1000n*(7n*pp*pp-2n*pp+1n)),c*s**3n);
}
const tail=cd(48n*m3,b*b*81n*6n),pure=cd(29n*W,192n);
if(pure+total+tail>=W)throw Error('over budget');
console.log([pure,total,tail,pure+total+tail].map(String));
```

The next issue is extending the high-block loss calculation to more
digits while retaining localized tier weights, rather than inflating
every low tier by the deepest observed high multiplicity.
