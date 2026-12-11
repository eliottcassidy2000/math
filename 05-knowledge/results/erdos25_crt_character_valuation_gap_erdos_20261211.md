# Erdős #25: A CRT character gives an unbounded valuation-tag gain

**PROVED for the grouped rational-frame criterion.** At odd squarefree denominators the [valuation-tagged certificate](erdos25_valuation_tagged_dilation_capacity_erdos_20261211.md) can beat the optimal residue-only certificate by an unbounded factor, even with equal physical loads. We realize the difference in a countable bank of progressions with distinct physical moduli: its tagged bills are summable while its optimal raw-residue bills in the specified frames are not. This proves logarithmic density for that bank by the tagged theorem. It neither settles unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) nor rules out other presentations or density arguments for the same bank.

## One global constraint that disappears on every proper divisor

Fix an odd prime \(p\) and set \(r=p-1\). Let \(A=p\prod_{q\in\mathcal Q}q\), with distinct primes \(q>p\) in the progression \(1\bmod r\). For each prime \(\ell\mid A\), choose a surjective homomorphism \(\chi_\ell:(\mathbb Z/\ell)^\times\to\mathbb Z/r\) (a primitive-root exponent modulo \(r\)). Choose the finite set \(\mathcal Q\) so that
\[
  \sum_{q\in\mathcal Q}\chi_q(j)=0\quad(1\le j\le r).
\]
Indeed, the prime reciprocals in \(1\bmod r\) have divergent sum by the [prime-reciprocal form of Dirichlet's argument](https://arxiv.org/abs/0808.1408). Partition those primes \(q>p\) by the finite vector \((\chi_q(1),\ldots,\chi_q(r))\), with the choice of each \(\chi_q\) fixed in advance. One part has divergent reciprocal sum. Use any sufficiently long initial segment of that part with cardinality a multiple of \(r\). As \(\log(1+1/q)\ge 1/(2q)\), we can simultaneously make
\[
 E:=\prod_{\ell\mid A}(1+1/\ell)
\]
as large as desired.

Use all residues in the kernel \(H\) of the CRT character \(\chi=\sum_{\ell\mid A}\chi_\ell\), with load 1 per residue. On \(1,\ldots,r\), the full character is exactly \(\chi_p\), so these integers represent the \(r\) unit orbits, one least positive representative for each. On the other hand, the projection of \(H\) to the units modulo **every proper divisor** \(B\mid A\) is onto: prescribe the coordinates of \(B\) and solve the remaining character value at any one omitted prime, using its surjectivity. The reductions of the uniform probability measure on \(H\) are therefore the same as those of the uniform measure on all units on every such quotient.

## Exact raw return and the squarefree tag return

The [multiplicative orbit-minimum formula](riemann_erdos25_grouped_dilation_orbit_minima_prime_power_20261211.md) for equal loads on one subgroup says the exact raw optimum is the sum of reciprocal least positive representatives of all \(H\)-orbits of multiplier residues, using \(A\) for zero. At gcd \(d\mid A\), dividing by \(d\) gives the action of \(H\) on units modulo \(A/d\). If \(d>1\), the projection just proved makes this a single orbit, with absolute minimum \(d\). At \(d=1\) the minima are exactly \(1,\ldots,r\). Consequently, writing \(H_r=\sum_{j=1}^r1/j\),
\[
 \beta_{\mathrm{raw}}=H_r+\sum_{\substack{d\mid A\\d>1}}\frac1d=H_r+E-1.
\]
An immediate derivation of the orbit rule: average numerator-keyed weights over the source subgroup, using the matching permutation on targets. On each orbit of multipliers the averaged weights share one unit capacity and are all spent optimally at its least representative.

In the tagged model, use only tags \(s\mid A\). For each such \(s\), apply each of the unit multipliers \(1,\ldots,r\) with weight 1. Their target unit cosets are pairwise disjoint within a tag, and the integer product lets us divide out the recovered tag before reducing the unit part modulo \(A\). The raw-residue channel reduces first and loses the missing prime coordinates. Then
\[
 \beta_{\mathrm{tag},\,s\mid A}=E H_r.
\]
This is optimal among these tags: an averaged unit program at each tag has optimum \(H_r/s\), and each tag can independently attain it. All the multipliers used are at most \(Ar<A^2\), so no unbounded dilation horizons are needed. If \(E\ge H_r\), the multiplicative improvement over the exact raw optimum is at least \(H_r/2\); this goes to infinity with \(p\). Using additional smooth tags is not needed for the separation.

For example \(A=3\cdot7\cdot17=357\) works with the three quadratic characters, since the last two take the same value on \(2\). The sole unit minima are \(1,2\). In contrast, with \(A=15\) and the characters at 3 and 5, the first two integers lie in the same orbit and the other unit minimum is 7. Proper projections are still onto there, so projection surjectivity alone does not guarantee short representatives.

## Countable separation with distinct physical moduli

For group \(i\), take distinct odd anchor primes \(p_i\) so large that \(H_{p_i-1}\ge 2^{i+1}\); choose auxiliary banks with \(E_i\ge H_{p_i-1}\). Can require all auxiliary primes to exceed the anchor; the \(A_i\)'s are distinct by their least prime factors. Denote the associated kernel by \(H_i\). For \(b\in H_i\) use the frame \(Q=1,\ v=A_i,\ u=A_i-b\) with \(b\) represented in \([1,A_i-1]\). Here the reduction gcd is 1, the effective denominator is \(A_i\), and \(z=A_i n-u\equiv b\bmod A_i\) is positive for \(n\ge1\). Each frame contributes unit load once, irrespective of its number of rules.

For each \(b\) assign a nonempty finite list of distinct odd primes \(q'\nmid A_i\), disjoint from those for every other \(b\) in the group. Choose all \(q'\) larger than every physical modulus in earlier groups, and make the centered union of their multiples have Haar width \(\Delta_0\ge1/2\). This is possible since the complement has measure \(\prod_{q'}(1-1/q')\) and the surviving prime reciprocals diverge. Put \(t=2^e\) and use physical rows
\[
 d=tq',\qquad A_i n\equiv A_i-b\bmod d,\qquad n\ge d .
\]
These rows have exactly one class modulo \(d\) because \(d\) is coprime to \(A_i\). All physical moduli are distinct within and between groups, and each row is activated at its own modulus, as needed for the original catalog problem. The centered width is exactly \(\Delta_0/t\): the centered union lies in \(t\widehat{\mathbb Z}\), where division by \(t\) rescales the normalized Haar measure by \(1/t\).

Before rescaling the raw bill is \(B_i=A_i\Delta_0/\beta_{\rm raw}\ge A_i/(2H_{A_i})>1\), since any raw certificate pays at most \(H_{A_i}\) per source and we can take all \(A_i\ge9\). Choose the dyadic \(t\) making \(B_i/t\in[1,2)\). The optimally priced raw bills in these frames sum to infinity, but the tagged bills are at most \(2^{1-i}\). Apply the existing tagged summability theorem, also after restriction to any fixed residue cylinder. The argument establishes separation of these **criteria**, not a logarithmic-density counterexample or an optimality theorem over every possible regrouping of the original progressions.

## Exact replay

Seven finite CRT banks, including four controls with longer unit minima, check proper-quotient uniformity, literal orbit enumeration, the tagged return, and the physical residue rule. Fractions are exact; the unbounded result is analytic rather than an extrapolation.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const red=(n,d)=>{let g=gcd(n,d);return [n/g,d/g]};
const add=([a,b],[c,d])=>red(a*d+b*c,b*d);
const mul=([a,b],[c,d])=>red(a*c,b*d);
const inv=x=>[1n,BigInt(x)];
const sum=xs=>xs.reduce((a,x)=>add(a,inv(x)),[0n,1n]);
const eq=(x,y)=>{if(String(x)!==String(y))throw Error(x+" != "+y)};
function logtab(p,r){
 for(let g=2;g<p;g++){
  const T=new Map();let x=1;
  for(let j=0;j<p-1;j++,x=x*g%p)T.set(x,j%r);
  if(T.size===p-1)return T;
 }
 throw Error("primitive root");
}
let trials=0,quotients=0,actionChecks=0,tagChecks=0,frameChecks=0;
for(const [P,cancel] of [[[3,7,17],true],[[3,5],false],[[3,7,11],false],[[3,11,13],true],[[3,13,19],true],[[5,13],false],[[7,13],false]]){
 const r=P[0]-1,A=P.reduce((a,b)=>a*b),L=P.map(p=>logtab(p,r));
 const x=n=>L.reduce((a,T,i)=>(a+T.get(n%P[i]))%r,0);
 const U=Array.from({length:A},(_,i)=>i+1).filter(n=>gcd(n,A)===1);
 const H=U.filter(n=>x(n)===0);
 const D=Array.from({length:A},(_,i)=>i+1).filter(n=>A%n===0);
 eq(H.length*r,U.length);
 for(const d of D.slice(1)){
  const B=A/d, hist=new Map();
  for(const h of H){const z=h%B;hist.set(z,(hist.get(z)??0)+1)}
  eq(hist.size,Array.from({length:B},(_,i)=>i).filter(n=>gcd(n,B)===1).length);
  for(const m of hist.values())eq(m*hist.size,H.length);
  quotients++;
 }
 const minima=[],covered=new Set();
 for(let k=1;k<=A;k++){
  if(covered.has(k%A))continue;
  minima.push(k);
  for(const h of H){covered.add(k*h%A);actionChecks++}
 }
 eq(covered.size,A);
 const M=minima.filter(n=>gcd(n,A)===1),F=sum(M),E=sum(D);
 if(cancel)eq(M,Array.from({length:r},(_,i)=>i+1));
 else if(M.length!==r||M.every((n,j)=>n===j+1))throw Error("missing control "+P+" "+M);
 eq(sum(minima),add(F,sum(D.slice(1))));
 let tag=[0n,1n];
 for(const d of D)for(const m of M){
  const k=d*m;
  eq(gcd(k,A),d);
  if(k>A*A)throw Error("cutoff");
  tag=add(tag,inv(k));tagChecks++;
 }
 eq(tag,mul(E,F));
 for(const b of H.slice(0,10))for(let n=1;n<=150;n++){
  const a=A-b, z=A*n-a, d=8*(A+2);
  eq(z%A,b);eq(gcd(d,A),1);
  const j=Array.from({length:d},(_,v)=>v).find(v=>(A*v-a)%d===0);
  if((z%d===0)!==(n%d===j))throw Error("physical row");
  frameChecks++;
 }
 trials++;
}
console.log({trials,quotients,actionChecks,tagChecks,frameChecks});
```

Output: `trials=7, quotients=37, actionChecks=4640, tagChecks=112, frameChecks=9600`.
