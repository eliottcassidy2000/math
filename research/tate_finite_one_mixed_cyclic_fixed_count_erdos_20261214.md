# A single mixed cyclic count joins the two finite tame Tate marks

**PROVED, finite tame level.** Let (K) be a (p)-adic local field with residue size (Q). Fix (ell
e p) and (N=ell^n). For two split Tate curves, the separate symplectic conjugacy classes of calibrated tame inertia (gamma) and arithmetic Frobenius (F), together with the *fixed-point counts of mixed words*, determine the joint paired action. More precisely, **at most one additional cyclic-word count per pair of candidates** is needed, chosen from a representative of the first candidate. Separate classes alone do not suffice, even if one also counts every (gamma^x F). This is a candidate-comparison certificate, not an assertion of one universal nonadaptive query.

Inputs: [Littlewood's tame coordinates and infinite orbit](https://github.com/eliottcassidy2000/math/commit/f62c551c128bcfbc70692235769b10541d7b0b8a), [Weil's finite paired equivalence including a movable unmarked line](https://github.com/eliottcassidy2000/math/commit/50f51e0aced6ee54adfffec6b7e2a71001d2080c), and [Euclid's alternative counts-only bank over extensions](https://github.com/eliottcassidy2000/math/commit/cc953912829dfd4b4187b119722534f836585380). The archive analogy is the [rank-four A203069 seam](https://github.com/eliottcassidy2000/math/commit/20b9483509f7f8b5885380e2a4ac7c7ecc29739e): knowing the marginal arithmetic filter is not the same as finding a shared affine coset. Here the decisive extra mark is a mixed cancellation, and it can be queried with a scalar count.

## Exact comparison

Write (R=ℤ/N), (H=\min(n,v_\ell(Q-1))), and choose joint calibrated generators so that
[
 ρ(γ)=\begin{pmatrix}1&m\\0&1\end{pmatrix},
 \qquad
 ρ(F)=\begin{pmatrix}Q&a\\0&1\end{pmatrix}.
]
Here (m) is taken modulo (N), and the unramified Kummer coordinate (a) is well-defined modulo (ell^H). Indeed the tame inertia entry is the uniformizer valuation, the principal unit is (ell)-divisible, and a change of lift adds a multiple of (Q-1) to (a). The paired target is fixed, but the embedded cyclotomic line and its points are unmarked. By the finite paired criterion, equivalence is exactly the existence of **one** square unit (s^2) satisfying
[
 m'=s^2m\pmod{\ell^n},\qquad a'=s^2a\pmod{\ell^H}.
]
The separate conjugacy classes give the same conditions but with possibly different square units. This one-generator version also follows directly by writing the lower-left entry (c) of a determinant-one intertwiner: it annihilates both cocycles and (Q-1); unless both matrices are the identity its upper-left entry is a unit, and the determinant equation removes (c) from the upper-right comparison.

If a coordinate vanishes at its stated precision, there is no joint condition left to test. Otherwise let (v=v_\ell(m)<n), (w=v_\ell(a)<H). The unit ratios (r_m=m'/m) and (r_a=a'/a) of the stripped coordinates are each known to be squares at their respective precisions (n-v) and (H-w). A common square exists exactly when they agree modulo (ell^{\min(n-v,H-w)}); the square unit realizing the higher-precision ratio then realizes both. If (ell=2,H=1), this agreement is automatic since every unit is odd.

For the remaining cases put (z=\max(0,v-w)), (y=ell^z), (S_y=1+Q+\cdots+Q^{y-1}), and (D=\min(n,H+z)). We have (v_\ell(S_y)=z) by the usual binomial valuation argument (odd (ell) with (Q\equiv1\pmod\ell), or (ell=2) with (Q\equiv1\pmod4)); (y=1) works when (z=0). Thus (S_ya) is divisible by (ell^v), and one can choose (x) with (xm+S_ya\equiv0\pmod{\ell^D}). This choice is independent of the lift of (a), since (S_y(Q-1)=Q^y-1).

The mixed word (γ^x F^y) has upper diagonal (Q^y) and upper-right entry (xm+S_ya). Its fixed submodule in (R^2) has order
[
 N\gcd(N,Q^y-1,xm+S_ya).
]
For the first candidate the order is maximal given (Q^y), namely (Nell^D). For the other candidate it is the same iff (xm'+S_ya'\equiv0\pmod{\ell^D}). Using the original cancellation this is equivalent to (S_ya(r_a-r_m)\equiv0\pmod{\ell^D}). Since (D-z-w=\min(n-v,H-w)), the single scalar count checks the exact missing compatibility. Hence all cyclic counts recover precisely the simultaneous **unit** orbit (the same proof uses separate count valuations in place of the marginal square conditions); the two marginal conjugacy classes upgrade it to the simultaneous **square** orbit. A common nonsquare rescaling preserves every count, so counts alone cannot generally do this. These are counts of fixed vectors of specified Galois elements, not an assumption that the corresponding fixed field has a given finite degree.

## Hostile control and exact replay

Use (Q=101), (N=125), and ((m,a)=(5,1)) against ((5,4)). Inertia agrees, and Frobenius agrees separately via the square (4); in every word (γ^x F) the upper-right entry is a unit on both candidates, so the counts agree. But (Q^5=1\pmod{125}) and (S_5=5\pmod{125}). The single word (γ^{-1}F^5) has (125^2) fixed points for the first and (125\cdot 5) for the second. These are actual tame Kummer coordinates over (ℚ_{101}), since the residue unit group has order (100).

The JavaScript replay below independently compares the mixed-count predicate to the direct simultaneous square orbit on **750,568** ordered pairs, with **26,984** pairs passing both separate classes but failing the joint test. The (N=125) run samples the displayed subset of inertia coordinates and exhausts the unramified coordinates; other listed levels are exhaustive.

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

This is a local finite observation theorem. It neither constructs an absolute shtuka nor implies any global height estimate.
