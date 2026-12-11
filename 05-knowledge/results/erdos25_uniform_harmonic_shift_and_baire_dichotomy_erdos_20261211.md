# Erdős #25: Uniform harmonic shift stability and the category dichotomy

**PROVED, a reduction for arbitrary distinct moduli.** Integer translations can change the activated hit set on a subset of positive upper *natural* density. But with logarithmic weights, the error is uniformly \(O(1/\sqrt{\log\log X})\), even over every starting phase and every congruence system. This turns finite-horizon phase maximization into an exact criterion: if the worst harmonic counts stay above Haar along any sequence of horizons, a **fixed** common profinite phase has no logarithmic density. In fact a comeager set of phases then has no logarithmic density, even though almost every phase has natural density. This does not decide whether such a sequence exists for any system.

## 1. A uniform reciprocal bound for primitive sets

Call positive integers primitive if no two distinct members divide one another. For \(X\ge 3\),
\[
 \sup_{A\subset[1,X]\ {\rm primitive}}\sum_{m\in A}\frac1m
 \asymp \frac{\log X}{\sqrt{1+\log\log X}}. \tag{1}
\]
Here is a short proof suited to uniformity. For \(p\le X\) take independent geometric \(E_p\) with \(\Pr(E_p=e)=(1-1/p)p^{-e}\), \(e\ge0\). Each integer \(m\) supported on those primes then has probability \(1/(m\,Z_X)\), where \(Z_X=\prod_{p\le X}(1-1/p)^{-1}\asymp\log X\), by [Mertens' estimates](https://arxiv.org/abs/2002.03361).

Write \(E_p=I_p D_p\) where \(I_p\) is the indicator of a nonzero exponent and \(D_p\ge1\) has the conditional positive law, independent of \(I_p\). Realize \(I_p=B_p U_p\) with independent Bernoulli \(B_p\) of mean \(2/p\) and fair Bernoulli \(U_p\), independent also of \(D_p\). Condition on \(B_p,D_p\). The remaining possible integers form an equiprobable Boolean cube of dimension \(J=\sum B_p\), with divisibility corresponding to inclusion. An antichain occupies at most the central binomial fraction \(O((1+J)^{-1/2})\): a random maximal chain hits at most once, giving the usual Lubell bound. Chebyshev with \(\operatorname{Var} J\le\mathbb E J\) gives an unconditional bound \(O((1+\mathbb E J)^{-1/2})\). Now \(\mathbb E J=2\sum_{p\le X}1/p\asymp\log\log X\) as \(X\to\infty\).

For the reverse order, \(\sum E_p\) has variance \(\sum p/(p-1)^2=O(1+\log\log X)\). The probability that \(\prod p^{E_p}\le X\) is \((\sum_{n\le X}1/n)/Z_X\), bounded below by a positive constant. A Chebyshev window of width \(O(\sqrt{1+\log\log X})\) around the mean of \(\sum E_p\) retains at least half that constant probability after intersecting with the event that the product is \(\le X\). Some one integer rank in that window has the claimed reciprocal weight: its members are primitive because strict divisibility increases total exponent sum.

## 2. The only changed hits are primitive first contacts

Use one residue \(a_m\bmod m\) for each of any set of distinct moduli \(m\). Compare two activation schedules \(T_m^{(1)},T_m^{(2)}\) with \(|T_m^{(i)}-m|\le B\) for a fixed nonnegative integer \(B\). Allow either sign of the shift of a threshold. Let \(V_1,V_2\) be their activated unions on the positive integers.

A point \(n\) of their symmetric difference comes from some rule with \(n=m+r\), \(|r|\le B\) and \(a_m\equiv r\bmod m\). Let \(S_r=\{d:a_d\equiv r\bmod d\}\) within the given moduli. If a proper divisor \(d\in S_r\) of \(m\) exists, then \(n\ge m-B\ge d+B\) as soon as \(m\ge4B\). The rule \(d\) would already be active under **both** schedules and would hit \(n\), a contradiction. Apart from finitely many points \(n\le5B\), the difference is therefore contained in the union of \(r+\operatorname{Prim}(S_r)\) over \(|r|\le B\), where \(\operatorname{Prim}\) retains the elements with no proper divisor in the same set. This uses the divisor relation among the moduli, not among the original arbitrary phases.

Apply (1) to each offset, using \(1/(m+r)\le2/m\) once \(m>2B\). With
\[
 L_X(A)=\frac1{\log X}\sum_{1\le n\le X}\frac{\mathbf 1_A(n)}n ,
\]
we get \(L_X(V_1\mathbin\triangle V_2)=O_B((1+\log\log X)^{-1/2})\) uniformly over the entire rule system. This order is sharp for arbitrary systems at a **fixed horizon** even for \(B=1\): take the finite primitive rank in the lower bound of (1), zero phases, and compare thresholds \(m\) and \(m+1\). Each \(m\) in the rank is lost in the latter schedule.

For a common phase \(\alpha\in\widehat{\mathbb Z}\), let \(V(\alpha)\) be the hit set with residues \(a_m+\alpha\bmod m\) and the original thresholds \(m\). If \(k\) is a fixed integer, the arithmetic translate \(V(\alpha)+k\), on positive integers, agrees with the rule set with phases \(\alpha+k\) and thresholds \(m+k\), up to a finite boundary involving only integers within \(|k|\) of zero. The weighted sum of a set and its translate differs by \(O_k(1)\) before normalization, by summability of the weight differences and the endpoint error. Consequently
\[
 \sup_\alpha |L_X(V(\alpha+k))-L_X(V(\alpha))|
     =O_k((1+\log\log X)^{-1/2}). \tag{2}
\]
No bounded cutoff on the moduli or finite Haar approximation rate is assumed. The same proof covers thresholds \(m+1\) throughout.

## 3. One fixed phase attains the worst limiting harmonic count

Write \(F_X(\alpha)=L_X(V(\alpha))\),
\[
 H=\mu\!\left(\bigcup_m [a_m]_m\right),\qquad
 D=\limsup_{X\to\infty}\max_{\alpha\in\widehat{\mathbb Z}}F_X(\alpha).
\]
Each \(F_X\) factors through a single finite residue quotient, so its maximum is achieved and its superlevel sets are open. Retaining any finite list of rules gives \(\liminf_X F_X(\alpha)\ge H\) **uniformly** in the sense that \(\liminf_X\inf_\alpha F_X(\alpha)\ge H\). Indeed finite periodic class counts with any phases have uniform discrepancy in their fixed period and are unaffected in the limit by the finite activation thresholds. Increase the finite list.

For any basic clopen ball \([c]_Q\), a maximizer at any horizon can be moved into the ball by one of \(k=0,\ldots,Q-1\). By (2), the loss in \(F_X\) tends to zero uniformly over the maximizer and these finitely many moves. Thus for every \(u<D\) and \(N\), the open set \(\bigcup_{X\ge N}\{\alpha:F_X(\alpha)>u\}\) meets every clopen ball. Baire's theorem gives a comeager set with limsup \(D\).

For the liminf, translation by 1 on \(\widehat{\mathbb Z}\) is ergodic: it is one cycle on each finite quotient, whose functions exhaust a dense subspace of \(L^2\). As in the generic-phase argument, [Birkhoff's theorem](https://pmc.ncbi.nlm.nih.gov/articles/PMC1076138/) applied to the unactivated Haar union gives natural density \(H\) for almost every phase, using finite activated lists for the lower bound. This conull set is dense, so \(\bigcup_{X\ge N}\{\alpha:F_X(\alpha)<H+\epsilon\}\) is open dense for every \(\epsilon>0\) and \(N\). Intersecting all the open dense sets yields
\[
 \liminf_X F_X(\alpha)=H,\qquad \limsup_X F_X(\alpha)=D
 \quad\text{on a comeager set of fixed }\alpha. \tag{3}
\]
In particular \(D=H\) implies uniform convergence in \(\alpha\), and \(D>H\) forces logarithmic nonexistence for a comeager set of shifts. The dichotomy is for the harmonic counts themselves, not for natural counts. Consecutive harmonic averages differ by \(o(1)\) uniformly, so the full harmonic limit set on this comeager set is \([H,D]\). Equivalently a sequence of finite-horizon maximizing phases, allowed to vary with the horizon, suffices to find a counterexample *if it maintains a positive excess*. The general conjecture remains open because this excess is neither bounded away from zero for any system nor ruled out.

## 4. Why the analogous natural shift estimate fails

For a zero-phase primitive modulus set \(S\), shifting the hit set arithmetically by \(-1\) and keeping the original activation convention in the shifted phase differ exactly on positive points \(S-1\). Indeed \(n+1\) must have a divisor in \(S\) for the translated hit, and the shifted-phase hit exists precisely when one such divisor is strictly less than \(n+1\).

There are primitive \(S\) with positive upper natural density. For an explicit construction, [Ford's dyadic divisor estimate](https://arxiv.org/abs/math/0607473) gives a multiple-union Haar width tending to zero for the full block \((Y,2Y]\) as \(Y\to\infty\). Choose spaced dyadic blocks with total widths less than a small \(\eta\); in each new block discard multiples of all previously kept moduli. Each block is primitive internally. Choose the next \(Y\) beyond enough periods of the previous finite union that the count lost through \(2Y\) is at most \(4\eta Y\). The union is then primitive and has upper natural density at least \(1/2-2\eta\). Its logarithmically negligible shift error follows from (1), not from an ordinary-density estimate. For the separate measure/category contrast at *natural* scale, see the project's [lacunary activated construction](https://github.com/eliottcassidy2000/math/commit/d2e45a39aecb66f4d60395ea0848fa31bb331808).

## Exact replay

This uses uneven positive and negative threshold errors, checks 49,152 pairs of finite hit indicators including 332 discrepancies in the nonboundary range, and checks 2,043,477 individual translations. Plain JavaScript:

```js
let seed=20261211, cases=0, differing=0, translation=0;
const R=m=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%m};
const mod=(n,m)=>(n%m+m)%m;
for(let z=0;z<512;z++){
  const B=1+z%6, h=R(2*B+1)-B;
  const rows=[];
  for(let m=2;m<=64;m++)if(R(3)!==0)
    rows.push([m,mod(R(3)===0?R(m):R(2*B+1)-B,m),
      R(2*B+1)-B,R(2*B+1)-B]);
  const hit=(n,tag,phase=0)=>n>0&&rows.some(r=>n>=r[0]+(r[tag]??0)
    &&mod(n-r[1]-phase,r[0])===0);
  for(let n=1;n<=96;n++){
    if(hit(n,2)!==hit(n,3)&&n>=5*B){
      const ok=rows.some(([m,a])=>{
        const r=n-m;
        return Math.abs(r)<=B&&mod(r,m)===a&&
          !rows.some(([d,c])=>d<m&&m%d===0&&mod(r,d)===c);
      });
      if(!ok)throw Error("primitive envelope");
      differing++;
    }
    for(const [m,a] of rows)if(n-h>0){
      if((n>=m+h&&mod(n-a-h,m)===0)!==
         (n-h>=m&&mod(n-h-a,m)===0))throw Error("translate");
      translation++;
    }
    cases++;
  }
}
console.log({cases,differing,translation});
```
