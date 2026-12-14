# Reverse engineering absolute shtuka: how many cotangent digits do pointwise Tate returns hide?

**Proved locally on genuine split Tate families.** Even the complete marked (p^r)-torsion extension at *every* integral point of one unramified chart can lose logarithmically many digits of the normalized cotangent. We give the exact loss and an infinitesimal Kummer read that recovers the ordinary cotangent directly. We do not construct an absolute shtuka, an arithmetic Kodaira–Spencer class, or a height inequality.

## What the public sources do and do not expose

[Sutherland's December 14 verification](https://math.mit.edu/~drew/alpoge-anon-claude/) reports kernel acceptance of the 41 published target statements; semantic comparison with the intended conjectures is separate. [Scholze's answer and December 14 edit](https://mathoverflow.net/questions/518553/would-a-shtuka-over-operatornamespec-bbb-z-prove-effective-results-in-numbe) say that the public Lean material does not contain the shtuka definition, and point to a Weil-type base with intrinsic differentials and an arithmetic Kodaira–Spencer class as the Diophantine target. The [Brox reverse-engineering project](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering) distinguishes independent geometric degree comparisons from local coefficient models. Our experiment asks a narrower, decidable question about one local model. It measures the observational loss instead of inferring an unpublished definition from its consequences.

## Exact loss, including optimal families defined over Q_p

Let p be odd, K/Q_p unramified of degree f, O its integers, Q=p^f, and v(p)=1. For an integral polynomial P in one chart coordinate X and integer m≥1, compare the constant Tate parameter q_0=p^m with q_P(X)=p^m exp(pP(X)). Both define split Tate curves at every x in O (and are analytic parameters on the closed unit disc). At a point, preserve both marked ends in the usual Tate sequence μ_{p^r} → E[p^r] → Z/p^r. This compares the Kummer classes of the parameters, not just the torsion counts, Frobenius traces, or the semisimplification; see [Tate uniformization](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf). Equal marked classes at x are equivalent to P(x) in p^r O: a unit root of the parameter ratio must have trivial residue by bijectivity of p-power on the residue field, and log identifies 1+pO with pO. All marked prime-to-p torsion classes already coincide at every x, because the ratio is a principal unit. Thus the tame observations, even at every level, add nothing.

Put s=floor(log_Q(1+(Q−1)r)), computed by integer powers. If these marked classes agree for every x in O, then the normalized coefficient (1/p)dlog(q_P/q_0)/dX=P' lies in p^(r−s)O at every x. The exponent r−s is optimal. For degree at most D≥1, replace s by min(s,floor(log_Q D)), still sharply. Consequently one unramified chart with Q>D recovers all r normalized digits for degree at most D. For each fixed f the loss is unbounded with r. In the unrestricted degree case, at p=3 the depths r=27 and 127 leave exactly 24 and 122 normalized digits over Q_3; over its unramified quadratic extension the counts become 25 and 124. These are torsion depths, not Collatz stopping times.

**Proof.** Enumerate O by the increasing base-Q digit addresses a_i with digits represented by Teichmüller lifts and the j-th digit multiplied by p^j. More precisely this is a dense sequence in O, not an enumeration of the uncountable ring. Start with a_0=0. Write F_k(X)=∏_(i<k)(X−a_i) and W(k)=Σ_(j≥1) floor(k/Q^j). Each residue class modulo p^j is visited once per block of Q^j addresses; at x=a_k the class contains exactly floor(k/Q^j) earlier addresses. Thus v(F_k(x))≥W(k) for all x, with equality at a_k. This is the fixed-divisor calculation in [Bhargava's p-ordering method](https://www.sciencedirect.com/science/article/pii/S0022314X9892220X).

Expand P=Σ c_k F_k, c_k in O by monicity. Induction by evaluation at a_0,a_1,... proves v(c_k)≥max(0,r−W(k)) exactly when P takes values in p^rO: earlier terms already vanish modulo p^r, later terms vanish at the current address, and the pivot F_k(a_k) has valuation W(k). Since a_0=0, v(F'_k(0))=W(k−1). Hence the best lower bound term by term is max(r,W(k))−ν_Q(k), where ν_Q(k) is the largest j with Q^j dividing k. For ν_Q(k)=j, the least possible W(k) occurs at k=Q^j and is (Q^j−1)/(Q−1). For j≤s the least is r−s at j=s; for j>s the factorial cost starts at ≥r+1 and grows by Q^j while j grows by one. Truncate j for the degree-bounded result. Translation in O gives the bound at every x.

For sharpness, take P=p^(r−W(Q^s))F_(Q^s), with s truncated if required. Its single Newton term attains the bound at zero. The entire first Q^s digit block is Frobenius invariant, so the monic product and P have coefficients in Z_p. Sharpness does not require a family that varies with a choice of an auxiliary field generator.

## The ordinary first jet is a different observation

At X=x+ε with ε²=0, the ratio is exp(pP(x))(1+pP'(x)ε). If the constant term is already a p^r-th power, a p^r-th root in O[ε]/(ε²) exists if and only if pP'(x) belongs to p^r O: raising 1+bε to p^r multiplies b by p^r. Consequently the infinitesimal Kummer observation reads the ordinary dlog coefficient modulo p^r; it reads the normalized coefficient modulo p^(r−1). One extra torsion level of this *infinitesimal* observation reads r normalized digits, whereas pointwise readout loses exactly s in the worst case. For the extremizers above, at depths 27 and 127 over Q_3, the ordinary 1-jet is already visible at the same depth although every reduced point gives equality. We do not assume that observing reduced points tells us their coherent identification over the dual numbers.

This distinguishes three layers: pointwise Galois extension, compatible analytic family, and its infinitesimal restriction. Prior [forgotten-line lookahead](https://github.com/eliottcassidy2000/math/blob/main/research/tate_forgotten_line_exact_lookahead_depth_20261214.md) concerns identifying a submodule in one representation, not recovering a family derivative. Prior [wild field probes](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_witt_tate_tame_blindness_and_wild_probe_20261214.md) use extra fields to detect a pointwise Kummer coordinate. Here thicker *test objects*, rather than just added pointwise fields from the same chart, break the specific blind spot.

### Integer replay, p=3,5,7, depths 1–7

```js
const val=(n,p)=>{if(n===0n)return Infinity;let v=0;while(n%p===0n){v++;n/=p}return v};
let count=0;
for(const p0 of [3,5,7]){const p=BigInt(p0);for(let r=1;r<=7;r++){
 let k=1,s=0;while(k*p0<=(p0-1)*r+1){k*=p0;s++}
 const w=(k-1)/(p0-1),a=p**BigInt(r-w),mod=p**BigInt(r);
 let d=a;for(let j=1;j<k;j++)d*=BigInt(-j);
 if(val(d,p)!==r-s)throw Error("derivative");
 for(let x=0;x<Number(mod);x++){
  let v=a;for(let j=0;j<k;j++)v=v*BigInt(x-j)%mod;
  if(v!==0n)throw Error("value");count++;
 }
}}
console.log(count); // 1061733
```
