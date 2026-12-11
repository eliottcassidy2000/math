# Two cancellations raise the joint Pollock balance barrier

**Proved for the fixed 32,264 moment bank.** The two escaped positions +2 and +4 cannot share a radius √m/2+o(m^(9/40)). More precisely the liminf of their common radius excess divided by m^(9/40) is at least (1728²/(500·960⁸))^(1/40), about 0.31474. The proof at this exponent uses Siegel's theorem and is ineffective. A shorter elementary part already gives an m^(2/9) lower bound. The [sharp individual sixth-root scales](cauchy_pollock_sixth_root_individual_balance_joint_three_fourteenths_20261211.md) are unchanged. No wider common representation is ruled out.

## 1. Reduce both escaped targets to two nearby signed cubic arguments

Reuse the previous exact normal form. If both witnesses fit a radius √m/2+O(m^β), β<1/4, their medians lock, their positive doubled centers have the same integer value W∼√m, and their two integer shifts k,l satisfy

    W | P₂(k), P₄(l),      P_j(k)=2j+32259k+25k²−40k³,
    (k−l)(20(k+l)−9)=2(ρ₄−ρ₂).

Here the two radial-square gaps Δ_j are integers with WΔ_j=P_j, and 2ρ_j≤Δ_j²+1. Write K=max(|k|,|l|). As in the earlier argument, K→∞, |k| and |l| are both asymptotic to K, and k=l is impossible since it would give W|4. If k,l have the same sign put e=l−k; otherwise put e=l+k. The second identity and the radial bound give

    |e| ≤ (40+o(1))K⁵/m+O(1),         K≤R−√m/2+o(1).

Indeed |2(ρ₄−ρ₂)|≤(1600+o(1))K⁶/m+1, and the other linear factor has magnitude (40+o(1))K in the same-sign case, or (2+o(1))K times |20e−9| in the opposite-sign case. These comparisons apply in all bounded-radius sequences under consideration.

Set x=24k−5 and y=ε(24l−5), with ε=+1 on the same-sign branch and −1 on the opposite-sign branch. Then x,y have the same sign for large m. Put h=y−x, z=x+y. They satisfy

    h ≠ 0,   |h| ≤ (960+o(1))K⁵/m+O(1),    |z|∼48K.

On the same-sign branch h=0 would mean k=l. On the opposite-sign branch h≡10 mod24. Depress the two cubics:

    F=−5x³+Bx+C₂ =1728 P₂(k),
    G=−5y³+By+εC₄ = ε·1728 P₄(l),
    B=2323023, C₂=11621402, C₄=11628314.

Both F,G are literal multiples of 1728W. Write δ=εC₄−C₂ and σ=εC₄+C₂; both are nonzero in both branches.

## 2. An elementary squared-multiple obstruction

Let D=G−F, S=G+F and form two integer combinations:

    4D = −15h z² −5h³+4Bh+4δ,
    U = 3h S−z D = (−10h³+2Bh−δ)z+3hσ,
    J = (10h²−2B)(4D)−15zU
      = 15δz²−45hσz+H,
    H = −50h⁵+50Bh³+40δh²−8B²h−8Bδ.

All these are multiples of 1728W. The quadratic combination L=15U²−2(4D)J cancels the h⁶z² term and is a multiple of (1728W)². Its leading remaining term is

    L = 450δ h z⁴
      + O((1+|h|)² |z|³+(1+|h|)^4 z²+(1+|h|)^8).

For a sequence with K=O(m^(2/9)), the three error-to-leading ratios are controlled by |h|/|z|, |h|³/|z|² and |h|⁷/|z|⁴, all o(1) using the bound on h; this is also true when h stays bounded and nonzero. Thus L is nonzero eventually. Since W²∼m, its divisibility and size imply

    m^(2/9) / (768000·23249716)^(1/9) · (1−o(1)) ≤ K.

Here 23249716 is the larger |δ| and the constant is about 0.033696. This proof is elementary. It crucially preserves both marks: projecting to D or S separately would lose the squared divisibility.

## 3. One more cancellation, and finiteness of its zero set

Subtract the z² term from J in the quadratic combination. The new multiple of (1728W)² is

    V(h,z)=15U²−2(4D)(J−15δz²).

Its z⁴ term vanishes identically. As a polynomial in z it has cubic coefficient −1350σh²; the quadratic coefficient has degree four in h with leading term 900Bh⁴; the linear coefficient has degree at most four; the constant is −500h⁸+O((1+|h|)^6). In particular its weighted leading form, weighting h by 1 and z by 2, is

    −1350σh²z³+900Bh⁴z²−500h⁸.

At K=O(m^(9/40)) the h^8 term alone can be of order m: h=O(m^(1/8)), z=O(m^(9/40)), and h²|z|³=O(m^(37/40)), h⁴z²=O(m^(19/20)). Hence V=−500h⁸+o(m). The difficulty is that the weighted principal form can vanish on real slopes. We instead prove the **exact integer zero set of V is finite**.

*Irreducible over Q(h).* A rational root z(h) of the cubic must have degree at infinity exactly two. If higher, the cubic term is uniquely dominant; if lower, the constant is uniquely dominant. The coefficient of h² in that rational root would then be a rational root of

    −27σ u³+18B u²−10=0.

For ε=+1 it has no root modulo 59 (coefficients in increasing order 49,0,52,27); for ε=−1 it has none modulo 41 (31,0,31,33). The leading coefficients are units, so this excludes rational roots and also proves the cubics squarefree. The replay checks both complete residue lists. The content of V as a polynomial in z is a unit over Q[h], since the cubic coefficient is a nonzero multiple of h² and the quadratic coefficient is 15δ² at h=0.

*Geometrically irreducible.* At h=0 the specialization is δ²(15z²+64B); its two finite roots are simple. The third branch is the unique pole branch: set z=u/h² and multiply V by h⁴. At h=0 the result is u²(15δ²−1350σu), with a unique nonzero simple root in Q. That pole branch is fixed by constant-field Galois, as follows also by formal implicit lifting at the simple root. Any factorization over the algebraic closure of Q would have its irreducible factors permuted transitively by Galois because V is irreducible over Q(h). The unique factor containing the pole branch is fixed, so there is only one geometric factor.

*Three places at infinity.* With t=1/h and z=u/t², multiply by t⁸. At t=0 we recover the displayed squarefree cubic in u, scaled by 50. Its three simple roots lift to three distinct branches of the projective normalization, all at infinity. Thus [Siegel’s integral-point theorem, in the three-places-at-infinity form](https://math.berkeley.edu/~vojta/cime/cime.pdf#page=59), makes V=0 have only finitely many integral (h,z) on each sign branch. Along our sequences |z|∼48K→∞, so V cannot vanish eventually. No bound on that exceptional finite set is asserted.

It follows that (1728²W²≤|V|≤500|h|⁸+o(m)). The bound for h then gives

    K ≥ (1728²/(500·960⁸))^(1/40) m^(9/40) (1−o(1)).

For any candidate sequence with bounded normalized radius excess, this is also a lower bound for that radius excess, up to o(m^(9/40)); an unbounded subsequence needs no check. This improves the joint exponent, not the individual constructions or a global integer cover.

## What transferred, and what did not

Riemann's two-budget hard tail and the pooled/curved quota follow-ups isolate a common direction before measuring the price of its complement. Here the precise corresponding operation is elimination between the two centered integer cubics *after* equating their doubled center. The remaining term is an exact multiple of W², not a Gaussian or independence approximation. Ramanujan's marked balanced-core reduction makes the same scope distinction: the joint statement is about a physical marked chart, not all unconstrained objects.

- [March polynomial predictor](https://github.com/eliottcassidy2000/math/commit/dadd52c12ae8c205e2cf13028b5e1163a16bdbc4): separate the literal coefficient report from a predictive compression. Here the weighted cubic gives the actual leading coefficients; no ranking-model claim transfers.
- [September sextic and endpoint audit](https://github.com/eliottcassidy2000/math/commit/455ba57a2ba7badaf2f49cb9add43040c5512191): distinguish a finite residual set from a universal obstruction. Here both sign cases require checking branches at infinity, not merely seeing an apparent cancellation in a sample.
- [October Fricke cusp cancellation](https://github.com/eliottcassidy2000/math/commit/62771af470ca06c8bd7316ed79d2084748fce50d): eliminating one leading cusp is not the same as controlling the next one. Here V's three separate branches, rather than a dominant-power estimate, rule out infinitely many exact zeros.

Next: an effective treatment of the finite V=0 sets, or construction of a wider common witness using (3) from the preceding work and genuinely different integer radial factorizations. The balance lower bound does not approach a proof of the original conjecture merely by raising its exponent.

## BigInt algebra and leading-root replay
```js

function replay() {
  const B=2323023n,C2=11621402n,C4=11628314n, B0=32259n;
  const P=(j,k)=>2n*j+B0*k+25n*k*k-40n*k*k*k;
  const F=(x,C)=>-5n*x*x*x+B*x+C;
  const ck=(v,msg)=>{if(!v)throw Error(msg)};
  let checks=0, leading=0;
  for(const [eps,prime] of [[1n,59n],[-1n,41n]]){
    const sig=eps*C4+C2;
    for(let x=0n;x<prime;x++){
      ck((-27n*sig*x*x*x+18n*B*x*x-10n)%prime!==0n,"leading root");leading++;
    }
  }
  for(let k=-32n;k<=32n;k++)for(let l=-32n;l<=32n;l++)for(const e of [1n,-1n]){
    const x=24n*k-5n,y=e*(24n*l-5n),h=y-x,z=x+y,Cp=e*C4;
    const f=F(x,C2),g=F(y,Cp),d=g-f,s=g+f,delta=Cp-C2,sigma=Cp+C2;
    ck(f===1728n*P(2n,k)&&g===e*1728n*P(4n,l),"depression");
    ck(4n*d===-15n*h*z*z-5n*h**3n+4n*B*h+4n*delta,"short difference");
    const R=3n*h*s-z*d;
    ck(R===(-10n*h**3n+2n*B*h-delta)*z+3n*h*sigma,"first residual");
    const J=(10n*h*h-2n*B)*(4n*d)-15n*z*R;
    const H=-50n*h**5n+50n*B*h**3n+40n*delta*h*h-8n*B*B*h-8n*B*delta;
    ck(J===15n*delta*z*z-45n*h*sigma*z+H,"second residual");
    const L=15n*R*R-8n*d*J,a=-15n*h,b=-5n*h**3n+4n*B*h+4n*delta,
          p=-10n*h**3n+2n*B*h-delta,q=3n*h*sigma;
    const poly=-30n*a*delta*z**4n+90n*a*h*sigma*z**3n+
      (15n*p*p-2n*a*H-30n*b*delta)*z*z+
      (30n*p*q+90n*b*h*sigma)*z+15n*q*q-2n*b*H;
    ck(L===poly,"quadratic residual");
    ck(-30n*a*delta===450n*h*delta,"leading mixed term");
    const V=L+120n*delta*z*z*d;
    ck(V===15n*R*R-8n*d*(J-15n*delta*z*z),"third cancellation");
    const poly2=90n*a*h*sigma*z**3n+(15n*p*p-2n*a*H)*z*z+
       (30n*p*q+90n*b*h*sigma)*z+15n*q*q-2n*b*H;
    ck(V===poly2,"cubic in z");
    if(h===0n)ck(V===delta*delta*(15n*z*z+64n*B),"finite-place specialization");
    checks++;
  }
  return {checks,leading,elementaryConstant:Math.pow(768000*23249716,-1/9),
    strongestConstant:Math.pow(1728**2/(500*960**8),1/40)};
}

console.log(replay());
```
