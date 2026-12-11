# Erdős #25: overlapping composite exclusions from a low-occupancy sieve

**PROVED:** a deterministic sufficient condition for logarithmic density and a finite interval bound for overlapping composite exclusions. The unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open. This is complementary to the [conditioned coprime-block sieve](https://github.com/eliottcassidy2000/math/commit/4b431f7474adc739454d574fb701e0ad26ca5162): the underlying residue coordinates here are coprime, but the *exclusions themselves* may share them arbitrarily.

## 1. Encode a necessary occupancy condition

In a quotient coordinate \(k\), fix finitely many pairwise coprime periods \(p_v>1\) (not necessarily prime) and a set of \(\nu_v\) marked residues in each coordinate. Let \(I_v(k)\) be the indicator that \(k\) takes a marked residue modulo \(p_v\), and \(S(k)=\sum_v I_v(k)\). A hypergraph \(\mathcal H\) certifies exclusions if, for each edge \(J\), having \(I_v(k)=1\) for all \(v\in J\) implies that \(k\) is excluded by the selected congruence bank. There may be additional exclusions. Thus any survivor selects an independent vertex set and must have \(S(k)\le a\), where \(a\) is any valid upper bound on the independence number of \(\mathcal H\).

Write \(b_v=\nu_v/p_v\), \(\lambda=\sum_v b_v\), \(Z=\sum_v\nu_v\), and let \(S_0\) be the sum of independent Bernoulli variables of means \(b_v\). This comparison variable describes the complete residue period, not the observed frequencies before that period. For each odd \(L\ge1\), define
\[
\begin{split}
 B_*&=\Pr(S_0\le a)+\sum_{j=0}^{a}\binom{j+L}{j}\,e_{j+L}((b_v)_v),\\
 \mathcal E&=\sum_{j=0}^a\sum_{\ell=0}^{L-1}\binom{j+\ell}{j}\,e_{j+\ell}((\nu_v)_v),
 \qquad B=\min(1,B_*),
\end{split} \tag{1}
\]
where \(e_q\) is the elementary symmetric sum of order \(q\), with \(e_0=1\) and the out-of-range sums zero. Then **in every integer interval of length \(Y\)** the number of survivors is at most
\[
 B Y+\mathcal E. \tag{2}
\]
In particular its harmonic sum on \(1\le k\le Y\) is at most
\[
 B H_Y+3+\log\mathcal E. \tag{3}
\]
No bound assumes that the full period \(\prod_v p_v\) fits in the interval. The data can come from a graph with one huge connected component.

## 2. Truncate occupancy, not interactions between edge periods

For an integer \(z\ge0\), the even Bonferroni truncation \(\sum_{\ell=0}^{L-1}(-1)^\ell\binom z\ell\) majorizes \(1_{z=0}\) with excess at most \(\binom zL\). This follows directly from the alternating partial-sum identity for binomial coefficients; the truncation one step later is a lower bound. Apply this separately after designating a set of exactly \(j\) occupied coordinates. The polynomial
\[
 P(S)=\sum_{j=0}^{\min(a,S)}\binom Sj
               \sum_{\ell=0}^{L-1}(-1)^\ell\binom{S-j}{\ell}
\]
majorizes \(1_{S\le a}\) pointwise. Its expected excess at \(S_0\) is at most the extra term in \(B_*\), since \(\binom Sj\binom{S-j}{\ell}=\binom{j+\ell}{j}\binom S{j+\ell}\). Over integers, each factorial moment \(\binom Sq\) is a sum over products of \(q\) coordinate indicators, not over products of overlapping exclusions. CRT makes each such product of indicators a union of \(\prod_{v\in J}\nu_v\) distinct residue classes modulo \(\prod_{v\in J}p_v\). Its count in a length-\(Y\) interval differs from \(Y\prod_{v\in J}b_v\) by at most \(\prod_{v\in J}\nu_v\). Summing the coefficient-weighted errors gives exactly the valid error in (1). This proves (2) for \(B_*\), and the trivial bound \(Y\) handles the cap. For (3), cumulative counts are bounded by \(BY+\min(Y,\mathcal E)\); summation by parts charges the error through \(\mathcal E\) harmonically and the remaining squared-denominator tail by a constant.

Two convenient estimates for implementers are
\[
 \mathcal E\le(1+2Z)^{a+L-1},\qquad
 B_*\le\Pr(S_0\le a)+e^\lambda\lambda^L/L!.
 \tag{4}
\]
For the first, sum \(\binom{q}{j}\) over admissible \(j\) and use \(e_q(\nu)\le Z^q/q!\); for the second use \(e_{j+L}(b)\le\lambda^{j+L}/(j+L)!\). For the smallest odd \(L\ge 8(1+\lambda)\), the extra term is at most \(e^{-5\lambda}\) by \(L!\ge(L/e)^L\). If \(a\le\theta\lambda\) with \(0<\theta<1\), applying the exponential moment with parameter \(\log(1/\theta)\) also bounds \(\Pr(S_0\le a)\) by \(\exp[-(1-\theta+\theta\log\theta)\lambda]\). The harmonic startup cost from (4) is \(O((a+\lambda+1)\log(2+Z))\), while the bulk bound is exponentially small in \(\lambda\).

## 3. Deterministic logarithmic criterion for the original rule system

Normalize each residue \(0\le a_m<m\). Assign an excluded integer \(n\) to the least modulus \(m\) whose class contains it. If any matching rule is active, the least one is active also. Thus a real hit owned by \(m\) is \(n=a_m+mk\), \(k\ge1\), and avoids all earlier quotient exclusions from smaller moduli. An earlier compatible class of modulus \(d\) becomes a single quotient class modulo \(d/\gcd(d,m)\). It is enough to select any collection of those exclusions certifying the hypergraph edges. Iterating per owner, suppose the costs \(B_m,\mathcal E_m\) satisfy
\[
 \sum_m\frac{B_m}{m}<\infty,\qquad
 \sum_{m\le X}\frac{3+\log\mathcal E_m}{m}=o(\log X).
 \tag{5}
\]
Then the excluded integers have logarithmic density equal to the unactivated union's Haar measure, and the original survivors have its complement. Indeed their actual first-owner partition and \(1/(a_m+mk)\le1/(mk)\) bound the normalized harmonic mass from owners beyond any \(M\) by
\[
 \sum_{m>M}B_m/m+
 \frac1{H_X}\sum_{m\le X}(3+\log\mathcal E_m)/m.
\]
The limsup vanishes on sending \(M\) to infinity after \(X\). Finite prefixes give their exact Haar widths after finitely many startup discrepancies, proving the claim. With no useful certificate for a row one can use \(B_m=1,\mathcal E_m=1\). An exact short guard can be used first, applying the test to each compatible quotient phase and charging its first hit separately, as in the coprime-block argument; (5) is stated without that optional step.

## 4. Strict row-level comparison: a clique of composite bans

Take any finite bank of distinct primes \(p\ge R\), each with a single marked residue, and ban **each pair** of marked coordinates. All the known exclusions have composite periods \(pp'\), and a nonempty partition into disjoint coprime blocks cannot put this connected clique of exclusions into small blocks without discarding edges. There is no one-coordinate ban. The survivor constraint is exactly \(S\le1\). With \(\lambda=\sum_p1/p\), the full-period probability is at most \((1+2\lambda)e^{-\lambda}\), since the probabilities for zero or one are \(\prod(1-1/p)\) times \(1+\sum_p(1/p)/(1-1/p)\). Equations (1)–(4) retain this order before the full period, up to explicitly paid startup.

Compare any split into disjoint coprime blocks each using at most \(J\) of the primes, keeping only pair bans internal to those blocks. The total Haar mass banned this way is at most \((J-1)\lambda/(2R)\) by the union bound and \(p\ge R\). The same failure persists if one first conditions on at most \(J\) of the primes: the phase with none marked has measure at least \(1-J/R\), and every remaining crossing ban to a fixed zero coordinate disappears there. Thus for \(J\lambda/R=o(1)\) these bounded-support splits hardly reduce the width, even at full periods. The occupancy certificate instead gives an exponentially small bulk bound. For example choose banks with \(\lambda=\log R+O(1)\) by the divergence of prime reciprocals. With \(Z\) the number of primes, its \(\log\mathcal E\) is \(O(\lambda\log(2+Z))=o(\log\prod p)\), since \(Z\ge R\lambda\) and \(\log\prod p\ge Z\log R\).

This is an actual possible first-owner quotient: choose a new prime modulus \(m\) exceeding every \(pp'\) in the finite bank; for each smaller modulus \(pp'\) choose the class \(a_m+mk\) with \(k\) equal to the CRT of the two marked residues. Hence the intersecting exclusion structure is genuine and does not assume an arbitrary nonlinear guard. The comparison concerns **row certificates**, not strict containment of the complete infinite density classes or a counterexample to #25.

## Exact replay

The six banks include cliques, a cycle, a matching, and overlapping triple exclusions. They include composite coordinate period 4, multi-residue marks, signed translations, and several odd truncations. The replay builds the independent distribution and the residue errors with exact integers, then compares the pointwise majorant, the complete period, and arbitrary-start prefixes.

~~~js
const mod=(x,m)=>((x%m)+m)%m;
const cn=(n,k)=>{if(k<0||k>n)return 0;let p=1;for(let i=1;i<=k;i++)p=p*(n+1-i)/i;return Math.round(p)};
const bits=x=>{let z=0;for(;x;x&=x-1)z++;return z};
const fail=()=>{throw Error("check failed")};
const tests=[
 {p:[2,3,5,7,11],r:[[0],[1],[0],[3],[1]],k:2,kind:0},
 {p:[3,4,5,7,11],r:[[0,1],[1],[1,2],[3],[1,4]],k:2,kind:0},
 {p:[2,3,5,7,11],r:[[0],[1,2],[0],[3],[1]],k:2,kind:1},
 {p:[3,5,7,11,13],r:[[0],[1],[0,2],[3],[1,3,5]],k:3,kind:0},
 {p:[3,4,5,7,11],r:[[0,1],[1],[1,2],[3],[1,4]],k:2,kind:2},
 {p:[2,3,5,7,11],r:[[0],[1],[0,2],[3],[1]],k:3,kind:3}
];
let graphs=0,models=0,periods=0,intervals=0,individuals=0,strict=0;
for(const {p,r,k,kind} of tests){
 const t=p.length,R=p.reduce((a,b)=>a*b,1),nu=r.map(z=>z.length);
 const E=Array.from({length:1<<t},(_,i)=>i).filter(i=>bits(i)===k&&
   (kind===0||(kind===1&&[3,6,12,24,17].includes(i))||
    (kind===2&&[3,12].includes(i))||(kind===3&&[7,14,28].includes(i))));
 const ok=i=>E.every(j=>(i&j)!==j);
 const A=Math.max(...Array.from({length:1<<t},(_,i)=>ok(i)?bits(i):0));graphs++;
 const S=Array(t+1).fill(0n), e=Array(t+1).fill(0n), u=Array(t+1).fill(0n);
 for(let m=0;m<(1<<t);m++){
  let w=1n,g=1n,h=1n;
  for(let j=0;j<t;j++)if(m>>j&1){w*=BigInt(nu[j]);g*=BigInt(nu[j]);h*=BigInt(nu[j])}
  else{w*=BigInt(p[j]-nu[j]);g*=BigInt(p[j])}
  S[bits(m)]+=w;e[bits(m)]+=g;u[bits(m)]+=h;
 }
 if(S.reduce((a,b)=>a+b,0n)!==BigInt(R))fail();
 const mask=n=>p.reduce((m,d,j)=>m+(r[j].includes(mod(n,d))?1<<j:0),0);
 for(const L of [1,3,5,7]){
  const f=s=>{let v=0;for(let j=0;j<=Math.min(A,s);j++)
    for(let l=0;l<L;l++)v+=(-1)**l*cn(s,j)*cn(s-j,l);return v};
  let B=0n,Q=0n,err=0n;
  for(let j=0;j<=A;j++){
    B+=S[j]+BigInt(cn(j+L,j))*(e[j+L]??0n);
    for(let l=0;l<L;l++)err+=BigInt(cn(j+l,j))*(u[j+l]??0n);
  }
  for(let s=0;s<=t;s++)Q+=S[s]*BigInt(f(s));
  if(Q>B)fail();models++;
  let period=0n;
  for(let n=1;n<=R;n++){
    const m=mask(n),v=BigInt(f(bits(m)));
    if(v<(ok(m)?1n:0n))fail();
    if(v>0n&&!ok(m))strict++;
    period+=v;individuals++;
  }
  if(period!==Q)fail();periods++;
  for(const start of [-13,0,1,17,R-11,R+1]){
    let fsum=0n,right=0n;
    for(let i=1;i<=R+1;i++){
      const m=mask(start+i);fsum+=BigInt(f(bits(m)));right+=ok(m)?1n:0n;
      const r0=BigInt(R),N=BigInt(i);
      if(fsum*r0>Q*N+err*r0||right*r0>B*N+err*r0)fail();
      intervals++;
    }
  }
 }
}
console.log({graphs,models,periods,intervals,individuals,strict});
~~~

Recorded 6 banks, 24 complete-period comparisons, 124740 pointwise inequalities and 748584 interval bounds.
