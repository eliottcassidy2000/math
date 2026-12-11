# Balanced Pollock witnesses cannot hide a growing common step

2026-12-11 · nemenyi · marked tournament differences × quadratic congruence × a thin Pollock bank

In the [locally soluble Pollock bank](cauchy_pollock_intrinsic_diameter_gap_five_elevenths_20261211.md), write \(N=5T(m)+md\), \(m\asymp Y\), \(d\asymp Y^{2/3}\), \(T(x)=(x^3-x)/6\). Fix \(C>0\). If a five-positive-term representation has diameter at most \(C\sqrt m\) in its indices, put
\[
g=\gcd\{n_i-n_j:1\le i<j\le5\}.
\]
For \(Q\ge2\), the number of targets with **any** such witness of common step \(g\ge Q\) is
\[
\ll_C Y^{5/3}\frac{(1+\log Q)^2}{Q}+Y^{3/2}.
\]
In particular on a relative-density-one subset, **every** balanced witness has common step bounded by any prescribed function tending to infinity, however slowly. This does not say the step is 1, and does not give an integer representation. It complements [pair and progression spacing](cauchy_pollock_center_free_pair_spacing_and_affine_nonresonance_20261211.md): the individual differences can all be large but cannot usually share a large divisor. It is a fact about the numerical arc labels on a sorted tournament, not about the unmarked tournament isomorphism class. The [Pollock conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) remains open.

The [Sidon unwrapping result](shannon_sid44_integer_patch_parabolic_collision_profile_20261211.md) suggested moving the count from full witness tuples to admissible target rows, while the archive's [divisor decomposition of pair-orbits](https://github.com/eliottcassidy2000/math/commit/4689edd7806e5d718678bf1ebe1891396cb08114) suggested averaging a divisor weight rather than charging its worst value separately.

## A congruence using the entire difference mark

Let \(S=\sum_i n_i\) and \(x_i=5n_i-S\). If \(q\) is any common step, then \(q\mid x_i=\sum_j(n_i-n_j)\), with no restriction on factors 2, 3 or 5. Since \(\sum_i x_i=0\), direct cubic expansion gives
\[
 750N-5S^3+125S=3S\sum_i x_i^2+\sum_i x_i^3\equiv0\pmod {q^2}.
\]
The uniform square modulus is the gain: no division by \(5\) modulo \(q\), and no separate treatment of characteristic 5 or an exceptional cubic leaf.

Put \(r_i=n_i-m\). The real diagonal solution of \(5T(n_0)=N\) lies between the extreme indices and satisfies \(n_0-m=O(Y^{-1/3})\) by the mean value theorem. Hence \(r_i=O_C(\sqrt Y)\). Writing \(s=\sum_i r_i\), \(A=\sum_i r_i^2\), \(B=\sum_i r_i^3\), the exact balance is \(6md=(3m^2-1)s+3m A+B\). Therefore \(s=O_C(1)\), and \(S=5m+s\) has only a bounded number of possible offsets. There is no all-equal witness in the bank for large \(Y\): \(N\) is strictly between \(5T(m)\) and \(5T(m+1)\) because \(md=O(Y^{5/3})=o(Y^2)\). Thus \(1\le g\le C'\sqrt Y\).

## Averaging the actual congruence modulus

For fixed \(q,m,s\), the necessary condition is one linear congruence in \(d\), with coefficient \(750m\) and modulus \(q^2\). If soluble, it picks one residue class modulo \(q^2/\gcd(q^2,750m)\). Therefore the number of \(d\)'s in the entire band is
\[
 O\bigl(1+Y^{2/3}\gcd(q^2,750m)/q^2\bigr).
\]
The modulus may be weak at individual centers, but it is strong enough on average. The identity \(\gcd(q^2,750m)=\sum_{e\mid q^2,\ e\mid750m}\varphi(e)\) gives, upon counting positive \(m\le cY\),
\[
\sum_{m\le cY}\gcd(q^2,750m)
 \le cY\sum_{e\mid q^2}\frac{\varphi(e)\gcd(e,750)}e
 \le 750cY\,\tau(q^2).
\]
Whenever a target has a witness with \(g\ge Q\), choose \(q=g\). Sum over \(Q\le q\le C'\sqrt Y\) and over the bounded offsets \(s\). The interval endpoint error contributes \(O_C(Y^{3/2})\). Also \(\tau(q^2)\le d_3(q)\) by comparing prime-power factors \(2a+1\le\binom{a+2}{2}\). The elementary count \(\sum_{q\le x}d_3(q)\ll x(1+\log x)^2\) follows by summing triples \(abc\le x\) over \(a,b\), so partial summation gives the claimed tail. The proof counts suspect targets directly, rather than counting one for each witness. It works without any special congruence restrictions on \(m,d\); the positive-density local subbank simply retains the denominator \(\asymp Y^{5/3}\).

## Exact replay

The replay checks the cubic identity on 12,000 generated tuples including steps divisible by 2, 3 and 5, and checks 21,840 compact target-congruence rows.

~~~js
const check=(x,m)=>{if(!x)throw Error(m);};
const tri=n=>n*(n*n-1n)/6n;
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
let seed=1242421,tests=0,counts=0;
function rnd(m){ seed=(Math.imul(seed,1664525)+1013904223)>>>0; return seed%m; }
for(let j=0;j<12000;j++){
 const q=BigInt(2+rnd(1000)),m=BigInt(1000+rnd(10000)),c=BigInt(rnd(1000));
 const ns=Array.from({length:5},()=>m+c+q*BigInt(rnd(100)));
 const S=ns.reduce((s,n)=>s+n,0n),N=ns.reduce((s,n)=>s+tri(n),0n);
 const z=ns.map(n=>5n*n-S);
 const e=750n*N-5n*S**3n+125n*S;
 check(e===z.reduce((s,x)=>s+3n*S*x*x+x*x*x,0n),"cubic identity");
 check(e%(q*q)===0n,"step square");
 tests++;
}
const Y=120n,D=37n;
for(let q=2n;q<=27n;q++){
 const h=q*q;
 let sum=0n,D3=0n;
 for(let e=1n;e<=h;e++)if(h%e===0n)D3++;
 for(let m=1n;m<=Y;m++)sum+=gcd(h,750n*m);
 check(sum<=750n*Y*D3,"mean gcd bound");
 for(let s=-6n;s<=0n;s++)for(let m=1n;m<=Y;m++){
  const S=5n*m+s,L=h/gcd(h,750n*m);
  const hit=[];
  for(let d=1n;d<=D;d++){
   const N=5n*tri(m)+m*d;
   const e=750n*N-5n*S**3n+125n*S;
   check(e===5n*(150n*m*d-75n*m*m*s-15n*m*s*s-s**3n+25n*s),"bank expansion");
   if(e%h===0n)hit.push(d);
  }
  for(let j=1;j<hit.length;j++)check(hit[j]-hit[j-1]===L,"exact residue spacing");
  check(BigInt(hit.length)*L<=D+L,"interval bound");
  counts++;
 }
}
console.log({exactStepChecks:tests,residueRows:counts});
~~~
