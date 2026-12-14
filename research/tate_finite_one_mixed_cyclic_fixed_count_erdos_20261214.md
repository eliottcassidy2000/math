# One mixed cyclic count joins two finite tame Tate marks

**PROVED, finite tame level.** Let \(K\) be a \(p\)-adic local field of residue size \(Q\), and put \(N=\ell^n\) for \(\ell\ne p\). For two split Tate curves at this level, the separate symplectic conjugacy classes of calibrated tame inertia \(\gamma\) and arithmetic Frobenius \(F\), plus **at most one additional mixed cyclic-word fixed-point count per pair of candidates**, decide joint paired equivalence. The extra word can be chosen from a representative of the first candidate. Separate classes are insufficient even if supplemented by counts for every word \(\gamma^xF\).

Inputs: [Littlewood's tame coordinates](https://github.com/eliottcassidy2000/math/commit/f62c551c128bcfbc70692235769b10541d7b0b8a), [Weil's finite paired criterion with movable line](https://github.com/eliottcassidy2000/math/commit/50f51e0aced6ee54adfffec6b7e2a71001d2080c), and [Euclid's counts-only bank over extensions](https://github.com/eliottcassidy2000/math/commit/cc953912829dfd4b4187b119722534f836585380). The [A203069 rank-four XOR seam](https://github.com/eliottcassidy2000/math/commit/20b9483509f7f8b5885380e2a4ac7c7ecc29739e) supplies the archival move: satisfying separate arithmetic filters does not identify a shared coset. Here one mixed cancellation detects exactly that missing compatibility.

## Exact comparison

Write \(R=\mathbb Z/N\) and \(H=\min(n,v_\ell(Q-1))\). The calibrated matrices are
\[
 \rho(\gamma)=\begin{pmatrix}1&m\\0&1\end{pmatrix},
 \qquad \rho(F)=\begin{pmatrix}Q&a\\0&1\end{pmatrix}.
\]
The inertia entry \(m\) is the uniformizer valuation modulo \(N\); the unramified coordinate \(a\) is defined modulo \(\ell^H\). Changing a lift changes \(a\) by a multiple of \(Q-1\). The fixed pairing target is retained, but not a root label or a chosen cyclotomic line. By the finite paired criterion, simultaneous equivalence demands **one** square unit \(s^2\) with
\[
 m'=s^2m\bmod\ell^n,\qquad a'=s^2a\bmod\ell^H.
\]
The separate conjugacy classes give these conditions with possibly different square units, by applying the same upper triangular representation criterion to the individual matrices.

If a coordinate is zero at its stated precision, no joint compatibility remains. Otherwise put \(v=v_\ell(m)<n\), \(w=v_\ell(a)<H\), and let \(r_m,r_a\) be the ratios after stripping the corresponding powers of \(\ell\). The separate classes say that the ratios are squares at precisions \(n-v,H-w\). A single square realizes both exactly when the ratios coincide at the smaller precision; take any unit square root of the more precise ratio and lift it to \(R\). If \(\ell=2,H=1\), overlap agreement is automatic, since both ratios are odd.

In the remaining cases set \(z=\max(0,v-w)\), \(y=\ell^z\), \(S_y=1+Q+\cdots+Q^{y-1}\), \(D=\min(n,H+z)\). Then \(v_\ell(S_y)=z\): when \(z=0\) this is immediate, and otherwise it follows by iterating the binomial valuation \(v_\ell(U^\ell-1)=v_\ell(U-1)+1\), valid for odd \(\ell\) with \(U\equiv1\bmod\ell\) and for \(\ell=2\) with \(U\equiv1\bmod4\). Consequently \(\ell^v\mid S_ya\) and one can choose \(x\) with \(xm+S_ya=0\bmod\ell^D\). This condition is independent of the lift of \(a\), since \(S_y(Q-1)=Q^y-1\).

The matrix of the word \(\gamma^xF^y\) has diagonal \((Q^y,1)\) and upper-right entry \(xm+S_ya\). Its number of fixed vectors is
\[
 N\gcd(N,Q^y-1,xm+S_ya),
\]
by taking the kernel of the row \((Q^y-1,xm+S_ya)\). The first candidate has the maximum \(N\ell^D\); the second matches iff \(xm'+S_ya'=0\bmod\ell^D\). Subtract \(r_m\) times the original cancellation: this is equivalent to \(S_ya(r_a-r_m)=0\bmod\ell^D\). Since \(D-z-w=\min(n-v,H-w)\), the count tests exactly the missing precision. Expressions involving ratios are independent of their lifts at this modulus: \(xm\) is congruent to \(-S_ya\) modulo \(\ell^D\) and \(S_ya\) is divisible by \(\ell^{z+w}\), so only the lower of the two ratio precisions is needed.

The same proof, with the counts of \(\gamma,F\) supplying the two truncated valuations instead of the separate square conditions, shows that the complete bank of cyclic element counts recovers exactly the simultaneous **unit** orbit. A common nonsquare rescaling leaves every count unchanged. Adding the two marginal conjugacy classes upgrades this to the simultaneous **square** orbit. The word count refers to fixed vectors of a specified Galois element, not to an assumed finite extension of specified degree.

## Hostile control and replay

Set \(Q=101,N=125\), comparing \((m,a)=(5,1)\) to \((5,4)\). Inertia agrees and the separate Frobenius classes agree via the square \(4\). Every \(\gamma^xF\) gives an upper-right unit in both candidates, hence identical counts. But \(Q^5=1\bmod125\) and \(S_5=5\bmod125\); the word \(\gamma^{-1}F^5\) has \(125^2\) fixed points in the first case and \(125\cdot5\) in the second. Both coordinates are realizable over \(\mathbb Q_{101}\), whose residue multiplicative group has order \(100\).

The exact replay compares the mixed-count predicate to the direct joint square orbit on **750,568** ordered pairs. There are **26,984** pairs that pass both marginal classes but fail the joint test. The \(N=125\) run samples the listed subset of inertia coordinates and exhausts the unramified coordinates; other listed levels are exhaustive.

```js
let pairs=0, marginal=0, mixed=0;
for (const [l,n,Q] of [[2,4,3],[2,4,5],[2,4,17],[2,5,17],[3,3,7],[3,3,19],[5,2,11],[5,3,101],[7,2,29],[2,4,9]]) {
  const N=l**n, A=Array.from({length:N},(_,i)=>i), U=A.filter(s=>s%l);
  const val=(t,b=n)=>{let i=0;while(i<b && t%l===0){i++;t/=l}return i};
  const H=val(Q-1), L=l**H, types=[];
  let mod=(x,M)=>((x%M)+M)%M;
  for (const m of A.filter(i=>N<100||i<14||i%25===0)) for(let a=0;a<L;a++) {
    const v=val(m), w=val(a,H); let x=0,S=0,D=0;
    if (v<n && w<H && !(l===2 && H===1)) {
      const y=l**Math.max(0,v-w);
      for(let i=0,P=1;i<y;i++,P=P*Q%N) S=(S+P)%N;
      D=Math.min(n,H+Math.max(0,v-w));
      while(mod(x*m+S*a,l**D)) {if(++x>=N)throw Error('no cancellation');}
    }
    types.push({m,a,x,S,D});
  }
  for(const {m,a,x,S,D} of types) {
    const orbit=new Set(U.map(s=>(s*s*m%N)*L+s*s*a%L));
    const left=new Set(U.map(s=>s*s*m%N)), right=new Set(U.map(s=>s*s*a%L));
    for(const {m:M,a:B} of types) {
      ++pairs;
      const good=orbit.has(M*L+B), sep=left.has(M)&&right.has(B);
      if(sep)++marginal;
      const repair=sep && mod(x*M+S*B,l**D)===0;
      if(repair!==good)throw Error([l,n,Q,m,a,M,B,x,S,D]);
      if(sep&&!good)++mixed;
    }
  }
}
console.log({pairs,marginal,mixed});
```

This is a finite local statement, not a construction of an absolute shtuka or a global height estimate.
