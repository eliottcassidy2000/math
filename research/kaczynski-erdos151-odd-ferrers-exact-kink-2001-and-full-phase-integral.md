# Exact odd Ferrers mass kink and finite exclusion through 2001 rows

2026-12-22. Erdős #151 weighted local Ferrers tariff. Builds on [all-even Fourier optimum](https://github.com/eliottcassidy2000/math/commit/25f24067901feb5e9a9530f94207b53e52cf5ebf), [Gauss's beta-mixture](https://github.com/eliottcassidy2000/math/commit/69fb5050cfe113afe07265a02b6226af7cf16d39), [Riemann's eventual jump-interval proof](https://github.com/eliottcassidy2000/math/commit/e22ec8840a80d80cbdd9ca50f6189a7172f3c055) and [Hadamard's census through 1001](https://github.com/eliottcassidy2000/math/commit/38c8b9655d0c07dfb6089ea3d1a061f9c67d7c9e).

**New:** the exact mass-kink criterion, a single-boundary-term finite certificate that avoids computing any weighted median, an exact verified odd census through 2001 rows, and a closed coefficient for the whole fixed-imbalance lattice lower bound. The ultimate theorem and finite cutoff still leave an unbridged finite interval; this is not all-order #151.

## 1. Exact midpoint slope and kink

Let m=k+l, k<=l, d=l-k, positive mass t. Convex permutation symmetrization within each sign shore reduces the optimization to equal magnitudes t/k and (1-t)/l without increasing F. Set

    F(t) = sum_(r=1)^m 1/r E |t I/k - (1-t)(r-I)/l|,

where I is Hypergeom(m,k,r), and H=F(1/2).

At t=1/2, the sign of a nonzero term is sign(I-kr/m). Decompose its smooth derivative:

    (I/k+(r-I)/l)/r
        = 2/m + (d/(klr))(I-kr/m).

Under subset complement, r becomes m-r and I becomes k-I, so the expectation of sign(I-kr/m), taking sign at zero to be zero, changes sign. Its sum over r=1...m-1 cancels exactly; the full-set term has sign zero. Thus the midpoint smooth slope is

    G = (2d/m) H.

A tied term has I/k=(r-I)/l=r/m, so its derivative kink radius is 2/m times its probability. Write

    Z = sum_(r=1)^m Pr(I=kr/m) >=1.

The subgradient at half is [(2/m)(dH-Z),(2/m)(dH+Z)]. Therefore **equal total masses minimize a fixed reduced k,l profile iff dH<=Z**. Strict dH<Z gives unique minimizing mass. If gcd(k,l)=1 then only r=m contributes to Z and this is precisely dH<=1. This is exact, not a variance approximation.

Using Jensen E|Y|>=|EY| inside the beta mixture gives F(t)>=|2t-1|. If the odd profile is competitive with the balanced value f=g_n, n=(m-1)/2 and g_j=(4^j/binom(2j,j)-1)/(2j), then |t-1/2|<=f/2. The midpoint subgradient then gives the explicit all-t certificate

    F(t) >= H - max(0,dH-1) f/m.

If the right side exceeds f, the sign-count profile is excluded, without sorting breakpoints or optimizing t. The grouped even bound also gives F(t)>f whenever

    (1-f)g_k + (1+f)g_l > 2f.

The first test is especially useful because H can be obtained from just one hypergeometric probability per r.

## 2. One boundary probability per sample size

Put i=floor(kr/m). The hypergeometric PMF p_j satisfies

    (k-j)(r-j)p_j=(j+1)(m-k-r+j+1)p_(j+1).

Writing Q_j=(k-j)(r-j)p_j gives Q_(j-1)-Q_j=(mj-kr)p_j. Telescoping over j>kr/m yields E|I-kr/m|=2Q_i/m. Since the balanced signed value is m/(2kl) times I-kr/m,

    H = sum_(r=1)^(m-1) binom(k-1,i) binom(l-1,r-i-1)/(r binom(m,r)).

This expression agrees with Hadamard's modal hypergeom formula via complementary r pairing. It also admits a single O(m) product recurrence: P_1=1; if i remains unchanged from the preceding r, P_r=P_(r-1)(l-r+i+1)/(r-i-1); if i increments, P_r=P_(r-1)(k-i)/i. These are exact integer updates.

## 3. Directed integer verification through 2001

Use scale S=10^18. For each even value g_j store floor(S g_j); an upper bound is that floor plus 1. For each odd m, f has upper scale fU=floor(S g_n)+1. Apply the cheaper grouped bound with these directed roundings, then evaluate a lower integer FL for S H by adding the floors of the boundary summands. The function H-max(0,dH-1)f/m is increasing in H for 0<=f<=1, d<m. Thus the exact integer inequality

    m S (FL-fU) - max(0,d FL-S) fU > 0

excludes the profile. No floating outcome or tolerance enters the check.

Since the adjacent-shore balanced profile attains f by random deletion of one observation from the larger (the conditional mean lies between two adjacent knots of the smaller distribution, so the absolute-value loss is affine there), it suffices to test k<n.

The executed replay through odd m=2001 tested 499,500 nonbalanced profiles; 466,813 excluded by the cheap grouped bound; 32,687 by the exact tangent bound; none survives. Every odd m<=2001 therefore has the balanced reduced profile, with f_(m-1) exactly (and same signs/masses up to interchanging shores). For the adjacent profile the strict midpoint kink is automatic because d=1 and H<1, so the reduced mass is unique. Symmetrization establishes the optimum for arbitrary weights, not necessarily uniqueness of original individual weights at odd order.

```js
const M=2001,S=10n**18n;
let g=[0n],central=1n,p4=1n;
for(let j=1;j<=M;j++){
 const J=BigInt(j);central=central*(4n*J-2n)/J;p4*=4n;
 g[j]=S*(p4-central)/(2n*J*central)
}
let count=0,pruned=0,full=0;
for(let m=3;m<=M;m+=2){
 const n=(m-1)/2,fu=g[n]+1n,mm=BigInt(m),den=Array(m);
 let c=1n;
 for(let r=1;r<m;r++){c=c*BigInt(m-r+1)/BigInt(r);den[r]=c*BigInt(r)}
 for(let k=1;k<n;k++){
  count++;
  const l=m-k,d=BigInt(l-k);
  if((S-fu)*g[k]+(S+fu)*g[l]>2n*S*fu){pruned++;continue}
  full++;
  let P=1n,i0=0,FL=0n;
  for(let r=1;r<m;r++){
   const i=Math.floor(k*r/m); // exact: k*r integer <2^53 and distance to next integer >=1/m
   if(r>1){if(i===i0)P=P*BigInt(l-r+i+1)/BigInt(r-i-1);else P=P*BigInt(k-i)/BigInt(i)}
   FL+=S*P/den[r];i0=i
  }
  const extra=d*FL>S?d*FL-S:0n;
  if(mm*S*(FL-fu)-extra*fu<=0n)throw Error("unresolved "+m+","+k)
 }
}
if(count!==499500||pruned!==466813||full!==32687)throw Error("receipt");
```

For wholly integral address arithmetic the line computing i may instead be Number(BigInt(k)*BigInt(r)/BigInt(m)), which is identical throughout this finite range.

## 4. Full fixed-imbalance lattice coefficient

Riemann's exact jump interval lower bound at t=1/2 has independent potential beyond its first phase:
    E >= (1/(2l)) sum_(i=1)^(k-1) theta_i(1-theta_i) J_(k,i),
    theta_i={di/k}, J_(k,i)=binom(2i,i)binom(2k-2i,k-i)/(2i binom(2k,k)).
For each fixed d, uniformly on compact subintervals 0<x=i/k<1, central-binomial Stirling gives J=(1+o(1))/(2 sqrt(pi) k^(3/2) x^(3/2)sqrt(1-x)). Restrict to any compact interval, take the Riemann limit, and then increase to the whole interval using nonnegativity. Thus

    liminf m^(3/2) E >= I_d/sqrt(2 pi),
    I_d = integral_0^1 {dx}(1-{dx})/(x^(3/2)sqrt(1-x)) dx.

This uses all phases, not just the first. The symmetry x→1-x turns the weight into 1/[2(x(1-x))^(3/2)]. Put h=sqrt(x(1-x)); that weight is -2h''. For f_d={dx}(1-{dx}), distributional second derivative f_d''=-2d²+2d sum_(j=1)^(d-1) delta_(j/d). Integrate by parts twice (boundary vanishes) to find the closed form

    I_d = (pi/2)d² - 4 sum_(j=1)^(d-1) sqrt(j(d-j)).

It is four times d² times the concave trapezoid loss for h on the uniform d-segment grid. The first and last trapezoids alone give I_d>= (4/3)sqrt(d-1), because on [0,1/d] use h>=sqrt(x)sqrt(1-1/d), whose integrated lower bound minus the trapezoid is (1/6)d^(-3/2)sqrt(1-1/d). For every odd d>=3 this exceeds pi/2, whereas I_1=pi/2. Thus the full-phase coefficient already contradicts the fixed-d optimum budget sqrt(pi/2)/2 in m^(3/2) units. This supplies a different exact analytic endgame than Riemann's first-phase-only lower bound.

Combining the exact mass-kink criterion with the absolute-spacing bound in Riemann's Section 2 (and his prior localization) independently removes t for large m. Riemann's eventual theorem is thereby reinforced, not newly claimed in priority.

## Archive transfers

- [August transitive tournament hypergeometric decimation](https://github.com/eliottcassidy2000/math/blob/825af716242d51494bbe5121cd9d9e68fa97c2b6/01-canon/theorems/THM-3235-transitive-tournament-blowup-saddle-and-hypergeometric-decimation.md): exact factorial-normalized decimation preserves a marked block carrier and not merely its product radius. Here the PMF boundary telescopes all intermediate subset sizes without erasing the two labeled shores.
- [July continuous-pivot Kakeya median drift](https://github.com/eliottcassidy2000/math/blob/825af716242d51494bbe5121cd9d9e68fa97c2b6/01-canon/theorems/THM-1236-continuous-pivot-kakeya-median-drift.md): optimize a tilted absolute-value functional through its exact kink rather than sampling pivot values. Here complement pairing leaves the explicit midpoint tilt 2dH/m and the tied hypergeom weights pay the pinning invoice.
- [Moore weighted cut/permanent trapezoid bound](https://github.com/eliottcassidy2000/math/blob/825af716242d51494bbe5121cd9d9e68fa97c2b6/05-knowledge/results/moore_fixed_order_spectra_20261124/WEIGHTED-CUT-UPPER-AND-NESTED-APEX.md): concavity and exact trapezoid endpoint loss can replace an unmarked asymptotic. Here the whole CDF phase correction becomes literally a weighted trapezoid error.

The effective gap above 2001 and below the eventual threshold remains, independently of the much bigger unrestricted graph problem.