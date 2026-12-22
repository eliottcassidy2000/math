# A mixed-weight first-lower-factor obstruction to planar Keller mates

**Proved over characteristic zero (working over C suffices).** This is a first-coordinate exclusion, not a solution of JC(2). It extends the one-ray firewall to arbitrary lower faces, including a proper-power leading face. The argument is a negative/zero-weight counterpart of the archive's positive-weight factor-edge train (THM-2134), with an electrically inspired terminal-budget inequality.

## Statement

Give x,y integral weights a,b (not necessarily positive), write W=a+b. Suppose P has highest weight md with m>=2 and d>0, and initial form R^m, where R is a homogeneous polynomial of weight d, primitive (the gcd of its irreducible-factor multiplicities is 1). Suppose its next nonzero face S has weight E satisfying

    0 < E < md,       E+d > W,

and some irreducible divisor pi of R does not divide S. All other faces are arbitrary and strictly below E. Then any Q with {P,Q}=1, after finitely many target shears Q -> Q-c P^k, must have top weight md_Q = W-md and satisfy

    {R^m, in(Q)}=1.

Consequently if x divides R, no mate exists: every derivative of R^m is divisible by x^(m-1), so the terminal bracket cannot be scalar. In fact the same conclusion holds whenever R is nonconstant: both derivatives of R^m are divisible by R^(m-1). No assumption about an axis factor is necessary.

## Proof

Set B=R^m, Delta=md-E. A rational homogeneous C of weight w commuting with B also commutes with R. Euler's identity gives d R dC=w C dR (as an identity of one-forms, using the scalar d on the left). Hence C^d/R^w is constant, by taking logarithmic derivatives. Unique factorization and primitivity imply d divides w and C=c R^(w/d); negative exponents are allowed in the fraction field but not for polynomials.

If the top weight q of Q is below W-md, its bracket has weight <0. If it equals W-md, the top bracket must itself be 1, impossible by the factor of R^(m-1). If q>W-md, the leading bracket vanishes, so q=nd and its top form is cR^n with integer n>=0. For m|n, subtract cP^(n/m). This strictly decreases the integer top weight and preserves the bracket. It cannot continue past the fixed terminal bound. Thus a mate would eventually have n>=1 and m not dividing n.

Introduce the Rees parameter z, collecting weights:
    
    F(z)=R^m + S z^Delta + sum_{j>Delta} S_j z^j,
    G(z)=c R^n + sum_{j>0} Q_j z^j,
    {F,G}=z^D,                 D=(m+n)d-W.

The bracket treats z as constant. In the rational coefficient ring the formal branch R^k (F/R^m)^(k/m) commutes with F for every integer k, by formal differentiation. The formal train for G modulo z^D is a sum of such branches
     
    sum_{ell<D} c_ell z^ell R^k (F/R^m)^(k/m),
    k=n-ell/d, c_0=c.

Only ell with k integral occur. To prove this, subtract the already selected commuting branches. At the first outstanding coefficient ell<D the equation gives {R^m,C}=0; its weight is nd-ell. The rational centralizer calculation forces exactly the displayed seed. This is an induction on nonnegative integer defects, not an analytic expansion.

Choose j=floor(n/m)+1 and t=j Delta. Writing n=hm+r, 1<=r<m,

    D-t = h E + r d + E - W > 0.

So the coefficient at t lies inside the exact commuting train. In its leading seed, the selection of j copies of the first lower face has the nonzero term

    c binom(n/m,j) R^(n-mj) S^j.

It is the unique selection of j factors, since every positive defect is at least Delta. Fewer factors have strictly greater pi-valuation, since v_pi(S)=0 and all lower faces are polynomials. Write e=v_pi(R)>0. Thus this coefficient has exact valuation e(n-mj)<0.

No other seed can cancel it. A seed k<n is shifted by ell=(n-k)d. To contribute at t it can use at most floor((t-ell)/Delta) lower faces. Its coefficient valuation is at least

    e[k-m floor((t-ell)/Delta)]
        >= e(n-mj)+e(n-k)(md/Delta-1)
        > e(n-mj),

where the strict inequality uses E>0. This includes negative k. But the actual Q_t is a polynomial. Contradiction. This proves the exclusion.

The m=1 primitive case does not need a pole: scalar-producing face is the only remaining test after subtracting integer powers. For weight (a,b)=(q,-p), in(P)=x phi(x^p y^q), phi(0)!=0, the scalar sector y f(x^p y^q) has nonvanishing leading coefficient (1+p deg(phi)+q deg(f)) times the leading coefficients. This recovers THM-3551 even with arbitrary lower faces. In particular if P(x,0)=x, any term with positive y-degree and positive x-degree selects the maximal slope (i-1)/j>=0; the initial form on that ray is primitive (x has multiplicity 1 for positive slope; for zero slope x phi(y) also has multiplicity 1). The terminal equation is impossible unless no mixed terms occur. The surviving P=x+h(y) has all mates y+H(P). This is a direct weighted proof of a known type of injective-line special case, not a new general JC implication.

## Smooth unbounded examples, and where the proof stops

For any integers p>=1 and m>=2 use weights (1,-p), R=x(1+x^p y). Then

    P=x+R^m+T,

where T has arbitrary monomial support of weight <=0. Here d=E=1, W=1-p, pi=1+x^p y does not divide S=x. Thus every such P has no polynomial mate. This family allows two-dimensional Newton support and arbitrary low tails. At T=0 there are no critical points: P_y=m R^(m-1) x^(p+1); if it vanishes then x=0 or R=0, and P_x=1 at either. Hence affine submersion and unbounded degree do not remove the obstruction.

A genuinely sharp boundary of this argument occurs at E=0: the seed comparison loses its strictness, even when the selected factor is missing. If E+d<=W the pole can be terminal rather than preterminal, precisely as in the usual tame examples. If pi divides S for every factor the first lower face does not have the required valuation and factorwise root compatibility remains live. These are not claims of counterexamples.

## Archive and proof discussion bridges

- [THM-3551 one-invariant ray](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/01-canon/theorems/THM-3551-one-ray-planar-jacobian-mate-no-go.md), [THM-2134 positive-weight preterminal factor edge](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/01-canon/theorems/THM-2134-preterminal-factor-edge-power-dichotomy.md) are the immediate internal predecessors. For external background on Newton-face reduction see [Guccione et al.](https://arxiv.org/abs/1605.09430).
- [Moved tournament module weighted Newton polygon](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/tournament-deck-moved-module-newton-polygon.md): the two-dimensional weight retains the coefficient valuation through ties. Here retaining the named pi-valuation makes the first forbidden term uniquely minimal rather than merely a scalar weight.
- [Balanced p²qr Fano carry](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/05-knowledge/results/balanced_p2qr_fano_carry_planar_jacobian_20261209.md): its single nonliftable Fano line detects a determinant -2 invisible to parity. Our single missing factor pi plays the same exact certificate role: the other factors are not needed to establish nonpolynomiality.
- [Odd Pell Laurent residue obstruction](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/erdos367-odd-pell-laurent-residue-obstruction.md): one forbidden middle Laurent coefficient prices an entire ansatz; here the first pole strictly precedes the scalar terminal slot.
- [Euclid's rank-optimal planar-dual torsion forces total asymmetry](https://github.com/eliottcassidy2000/absolute-shtuka/blob/00dbf829320df06824c2d6fb96b8b79bafb1ba76/research/euclid-project03-rank-optimal-planar-torsion-forces-complete-asymmetry.md): each integral symmetry block has an independent strict valuation budget, preventing aggregate saturation. The analogous strict gap md/Delta>1 in the factor train prevents different seeds from repairing a forbidden pole. These are different mathematical objects, not an identification.
- Principia's read-only Collatz map still identifies exact terminal packet versus descent (R115). This proof succeeds in a different setting precisely because a preterminal defect has a monotone valuation that dominates all correction packets; it suggests seeking such a named invariant for the Collatz lifted packets but proves no Collatz implication.

## Integer replay of the strict-budget inequalities

```js
let checks=0,ties=0;
for(let m=2;m<=12;m++)for(let d=1;d<=9;d++)
for(let E=1;E<m*d;E++)for(let W=-5;W<d+E;W++)
for(let n=1;n<=4*m;n++){
 if(n%m===0)continue;
 let delta=m*d-E,j=Math.floor(n/m)+1,t=j*delta,D=(m+n)*d-W;
 if(!(t<D))throw Error("terminal");
 for(let k=0;k<n;k++){
  let s=t-(n-k)*d;if(s<0)continue;
  let v=k-m*Math.floor(s/delta);
  if(v<=n-m*j)throw Error("valuation");
  ties++;
 }
 checks++;
}
console.log({checks,ties});
```

Output: 4,189,020 terminal comparisons, 36,512,235 lower-seed comparisons. The inequalities for all integers including negative seed exponents are proved above; the replay is a check, not the source of the theorem.
