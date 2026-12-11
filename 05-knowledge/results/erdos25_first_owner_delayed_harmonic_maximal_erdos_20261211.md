# Erdős #25: late harmonic maxima via first-owner periods

**PROVED for the random block-phase model. The deterministic [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.** Activation at the actual modulus makes two rather different discounts possible: one uses the period of the residue class left after removing earlier owners; the other prices its density *inside its parent congruence*. No independence between blocks is needed.

## Statement

As in the [random block-phase theorem](https://github.com/eliottcassidy2000/math/commit/7b2d7cace6c9c59456a90fb0abc8fdfab7136340), partition the distinct moduli into finite blocks. In one block write \(C_d=[a_d]_d\) for its fixed unshifted cylinders, \(P=\operatorname{lcm}_d d\), and \(b=\mu(\bigcup_d C_d)\). Translate the entire block by a phase \(s\) uniform modulo \(P\); phases in different blocks can have any coupling. A rule starts at \(d\), or may be postponed to an arbitrary finite time (possibly depending on the phases).

Within a block define
\[
 E_d=C_d\setminus\bigcup_{e<d}C_e,\qquad c_d=\mu(E_d),\qquad
 \delta_d=d c_d,\qquad
 R_d=\operatorname{lcm}\big(\{d\}\cup\{e<d:C_e\cap C_d\ne\varnothing\}\big).
\]
Any smaller positive period of \(E_d\) may replace \(R_d\); it is a multiple of \(d\) when the layer is nonempty. Write \(H_m=\sum_{n=1}^m1/n\), and \(\Lambda(d,R)=\sum_{n=d}^R1/(nH_n)\). Skip \(c_d=0\).

The expected maximum over **all** cutoffs of the block's normalized harmonic contribution is at most
\[
 B_{\log}=\sum_d c_d\bigl(1+\min\{\log(1/\delta_d),\Lambda(d,R_d)\}\bigr).
 \tag{1}
\]
For ordinary averages it is at most
\[
 B_{\rm nat}=\sum_d c_d\bigl(1+\log(1/\delta_d)\bigr).
 \tag{2}
\]
For either one can take the minimum with the old \(b(1+\log(1/b))\). In particular:
- If the \(B_{\log}\) are summable, the activated union has logarithmic density almost surely, equal to the Haar measure of the translated full union. Summable \(B_{\rm nat}\) gives natural density as well. Survivor densities are the respective complements.
- If \(R_d\le d^{1+A}\) for all nonempty layers of modulus \(d\ge2\), with \(A\) bounded across the family, the logarithmic conclusion needs only \(\sum_j b_j<\infty\). In particular this holds when each nonempty layer has at most \(A\) compatible earlier cylinders in its block. More generally, with \(r_d\) such compatible predecessors, the condition \(\sum_{j,d} c_d(1+\log(r_d+2))<\infty\) suffices. The modulus \(1\) layer incurs unit cost, not a logarithmic singularity.
- For a **single** rule the maximal expected contribution is exactly \(1/d\) for both averages: each cutoff contains at most \(\lfloor N/d\rfloor\) legal hits, and the limiting density is \(1/d\). The early-hit entropy loss in the undelayed singleton example is absent.

## Proof

**The first owner preserves activation.** In the model \(n\ge d\), a hit at \(n\) is equivalent to \(n-s\) lying in \(E_d\) with \(d\le n\): the least matching modulus is already active if any matching modulus is. A later start may change ownership but only removes hits from this upper envelope. The layers partition the full union and \(\sum c_d=b\). An incompatible earlier rule has no effect within \(C_d\); a compatible one restricts the coordinate \((z-a_d)/d\) by a single class modulo \(e/\gcd(e,d)\). This proves the advertised period without dragging in irrelevant earlier moduli.

**Harmonic charge before and after one period.** Let \(f_d=1_{E_d}\) and fix \(s\). The part from \(d\le n\le R_d\) is bounded, uniformly over all cutoffs \(N\), by
\[
 \sum_{n=d}^{R_d}\frac{f_d(n-s)}{nH_n};
\]
indeed a term counted at \(N\) has \(1/H_N\le1/H_n\). Its mean is exactly \(c_d\Lambda(d,R_d)\), by translation at each fixed \(n\). For \(n>R_d\), put \(kR_d<n\le(k+1)R_d\), \(k\ge1\), with \(\lfloor(N-1)/R_d\rfloor\) as the last possible \(k\). Each such block has \(R_dc_d\) hits at most and adds at most \(c_d/k\) in unnormalized weight. Dividing by \(H_N\) bounds the entire late contribution by \(c_d\), deterministically. We thus obtain the second option in (1). For \(d\ge2\), telescoping \(1/(nH_n)\le\log(H_n/H_{n-1})\) gives \(\Lambda\le\log(H_{R_d}/H_{d-1})\); the latter is at most \(\log(A+2)\) when \(R_d\le d^{1+A}\), by comparing the harmonic sums with integrals. If \(d=1\), its layer has relative density one.

**Use the relative density on the progression.** For a given value of \(s\bmod d\), the first possible slot on the activated parent progression is some \(n_0\in[d,2d-1]\). If there are \(\ell\) slots at cutoff \(N\), then \(N\ge d\ell\). Reading the layer along the slots gives a binary mask of period \(R_d/d\) whose mean is \(\delta_d\), randomly rotated uniformly conditionally on \(s\bmod d\). Thus its contribution to the ordinary average is at most \(1/d\) times the ordinary one-sided maximal function of that mask. The cyclic weak maximal bound for a mask of density \(\delta\) is \(\Pr(M>t)\le\min(1,\delta/t)\): for any finite cap on interval length, greedily take the leftmost uncovered witnessing start in a long integer interval and its witnessing prefix. The chosen intervals are disjoint and cover all high starts, and their total mass bounds \(t\) times their total length. Divide by the length, let it tend to infinity using periodicity, and remove the cap. Integration gives \(\mathbb E M\le\delta(1+\log(1/\delta))\). Normalized harmonic averages are convex combinations of ordinary prefix averages by summation by parts, so this charge works for both. It also gives the old block-wide bound on ignoring activation. Taking the cheaper per-layer option before summing proves (1).

**Pass to infinitely many blocks.** For either choice of averaging, let \(M_j(s_j)\) be the block maximum. Tonelli gives \(\sum_j M_j(s_j)<\infty\) almost surely under the respective cost condition. Uniformly in \(N\), the omitted blocks beyond \(J\) can add no more than \(\sum_{j>J}M_j(s_j)\). Each finite-block union is periodic apart from finitely many startup exceptions, even for phase-dependent finite starts. Its Haar densities increase to that of the full translated union. Exhausting the finite unions proves the assertions. This is a maximal \(L^1\) argument, not an assumption of asymptotic independence or translation invariance of the joint phase law.

## Why the marked period matters

For instance \(C_4=[0]_4,C_6=[1]_6\) are disjoint, so \(R_6=6\), not \(12\), whereas changing the label of the 6-cylinder to zero makes them compatible. Both period size and relative density are properties of the labeled bank. Redundant rules are another sharp stress test: a block can have enormous nominal lcm while all its late layers have zero mass.

For a sequence illustrating the latter distinction, select a subset \(S\) of primes with \(\sum_{p\in S}1/p<\infty\) and \(\sum_{p\in S}(\log p)/p=\infty\). At stage \(j\ge2\), use a disjoint list of primes above \(\exp(j^2)\) with reciprocal sum between \(j^{-2}\) and \(2j^{-2}\), possible by divergence of the prime reciprocals. For each \(p\in S\) take a separate zero-residue block: include \(p\), and sufficiently many \(pq\), \(q\notin S\) prime, that \(\sum_q1/q\ge p\) in that block. All moduli are distinct. The full Haar widths are \(1/p\), but both the sum of reciprocal moduli and the old block entropy diverge. Only the first layer survives and both new charges are \(1/p\). This example is deliberately redundant, not evidence that either new criterion is necessary. The substantive case of (1) is that nonempty layers can each be priced on their own compatible period or conditional density even when the nominal period is huge.

Compare the [deterministic packed startup bound](https://github.com/eliottcassidy2000/math/commit/f58a15715f8df15f758a7e19022384c224534e91) and the [deterministic first-hit harmonic compression in a fixed guard fiber](https://github.com/eliottcassidy2000/math/commit/6b364c3dbf5a56595ecb6c70e1669e06d98dd59d). Here the moving first-owner layers and averaging the reciprocals **before** choosing a prefix replace worst-case packing. The unrestricted next test is whether the factor is truly needed when the residual is both sparse inside its parent and has a very long compatible period. In particular, this proof does not give an absolute \(O(b)\) expected maximum for every activated block, much less eliminate phase randomization in the original problem.

## Exact replay

All labelings on every nonempty subbank of \(\{1,2,3,4,5\}\), plus the marked compatibility tests on \(\{4,6\}\) and \(\{4,6,9\}\), check the owner identity, its compatible period, the mean of every early-position indicator, the relative-slot inequality, and the first-period and late harmonic inequalities by integer arithmetic. The positional inequalities are checked through two full nominal periods; the proof handles longer cutoffs.
 
~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b, mod=(a,m)=>((a%m)+m)%m;
const gg=(a,b)=>b?gg(b,a%b):a;
const fail=()=>{throw Error("check failed")};
let banks=0, layers=0, phaseChecks=0, prefixChecks=0, strict=0;
const testBanks=Array.from({length:31},(_,i)=>[1,2,3,4,5].filter((_,j)=>(i+1)>>j&1));
for(const D of [...testBanks,[4,6],[4,6,9]]){
  const P=D.reduce(lcm,1), N=2*P;
  let L=1n;
  for(let n=1;n<=N;n++){const v=BigInt(n);L=L/gg(L,v)*v}
  const W=[0n], H=[0n];
  for(let n=1;n<=N;n++){W[n]=L/BigInt(n);H[n]=H[n-1]+W[n]}
  const a=[];
  function visit(i){
    if(i<D.length){for(let r=0;r<D[i];r++){a[i]=r;visit(i+1)}return}
    banks++;
    const owner=z=>D.findIndex((d,k)=>mod(z,d)===a[k]);
    const facts=D.map((d,k)=>{
      const R=D.slice(0,k).filter((e,j)=>mod(a[j]-a[k],gcd(e,d))===0).reduce(lcm,d);
      if(R<D.slice(0,k+1).reduce(lcm,1))strict++;
      for(let z=0;z<P;z++)if((owner(z)===k)!==(owner(z+R)===k))fail();
      const size=Array.from({length:R},(_,z)=>z).filter(z=>owner(z)===k).length;
      layers++;
      return {d,R,size};
    });
    const observations=facts.map(({d,R})=>Array(R-d+1).fill(0));
    for(let s=0;s<P;s++){
      const q=facts.map(({d,R},k)=>{
        const E=Array.from({length:R-d+1},(_,j)=>d+j).filter(n=>owner(n-s)===k);
        for(const n of E)observations[k][n-d]++;
        return {E,first:0n,late:0n,active:0,slots:0,peakN:0,peakD:1};
      });
      for(let n=1;n<=N;n++){
        const idx=owner(n-s), direct=D.some((d,k)=>d<=n&&mod(n-s,d)===a[k]);
        if(direct!==(idx>=0&&D[idx]<=n))fail();
        for(let k=0;k<D.length;k++){
          const {d,R,size}=facts[k], v=q[k];
          if(n>=d&&mod(n-s,d)===a[k]){
            v.slots++;
            if(idx===k){v.active++;if(n<=R)v.first+=W[n];else v.late+=W[n]}
            if(v.active*v.peakD>v.peakN*v.slots){v.peakN=v.active;v.peakD=v.slots}
          }
          if(v.active*d*v.peakD>n*v.peakN || v.late*BigInt(R)>H[n]*BigInt(size))fail();
          // Check the first-period envelope exactly with common denominators H[t].
          if(n===1){
            const Q=v.E.reduce((z,t)=>z*H[t],1n);
            const M=v.E.reduce((z,t)=>z+W[t]*(Q/H[t]),0n);
            let f=0n;
            for(let t=1;t<=Math.min(N,R);t++){
              if(v.E.includes(t))f+=W[t];
              if(f*Q>M*H[t])fail();
            }
          }
          prefixChecks++;
        }
      }
      phaseChecks++;
    }
    facts.forEach(({R,size},k)=>{
      if(observations[k].some(v=>v*R!==P*size))fail();
    });
  }
  visit(0);
}
console.log({banks,layers,phaseChecks,prefixChecks,strict});
~~~

Counts: 959 banks, 3252 layers including empty layers, 35623 bank/phase choices, 120 strict compatible-period reductions, and 13289640 phase/layer/prefix checks of the main loop.
