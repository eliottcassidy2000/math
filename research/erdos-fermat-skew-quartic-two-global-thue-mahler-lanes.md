# Two global dyadic-cubic exclusions for the skew Fermat quartic

2026-12-22. Extends [Weil's affine Vieta skew-quartic rigidity](https://github.com/eliottcassidy2000/math/blob/b1ff4848a5801823267634e59564c674212067c6/research/weil-fermat-skew-quartic-affine-vieta-dyadic-rigidity.md). Riemann's local rational witnesses explain why a finite congruence sieve cannot settle the five remaining coefficients. We instead close **b=7 and 13** by an exact global Thue–Mahler classification, and reduce the other three to a sharply marked integral-root problem. The global exclusion here uses a published, externally computed exhaustive table, not an unverified new run of a Thue solver.

## 1. Source and correct marked transforms

For P_b(s)=64s³+64s²+bs−1, put t=8s and F_b(X,Y)=X³+8X²Y+bXY²−8Y³. Then F_b(t,1)=8P_b(s). If P_b(s)=2^k with integer s≥1, this is a primitive binary cubic Thue–Mahler solution with allowed prime set {2}; t is a positive multiple of 8.

Use the [von Känel–Matschke data page, cubic Thue–Mahler Table 1](https://bmatschke.github.io/solving-classical-diophantine-equations/#thue-mahler-equation), its [explicit complete primitive solution table for |D|≤3000 and S={2,3}](https://bmatschke.github.io/solving-classical-diophantine-equations/thue-mahler-equation/thueMahler__maxD3000_n2.txt), and [the authors' algorithm and completeness discussion, section 5](https://arxiv.org/pdf/1605.06079v1#page=66). We enlarge the allowed prime set to {2,3}, so exclusion there is stronger. The table uses the opposite discriminant sign to the standard cubic formula; we use its exact coefficient tuple as well as its header, avoiding sign ambiguity. Only the filtered rows needed for these two marked lines are cited here, not the database reproduced.

### b=13: unimodular shift

Let G(U,V)=U³+4U²V−3UV²−4V³. Direct expand:
 F_13(t,1)=G(t+4,−1).
The GL2 substitution has determinant −1, preserves primitivity, and the standard discriminant is +1708. The source table displays G under header (1,4,−3,−4), D=−1708, lines 10996–11005 (zero-based as displayed by the retrieved text). Inspect its finite complete primitive solution row. On the marked lines V=±1 the possible U have absolute value at most 4 (also after allowing simultaneous sign change). But t+4>4 for every t=8s>0. Thus no solution. There is no unbounded exponent assumption or local approximation.

### b=7: **index-two descent** before the unimodular reduction

Standard discriminant of F_7 is +8356, outside the table range. Change the integral chart first:
 J(X,Y)=2 F_7(X/2,X/2+Y)=2X³−X²Y−17XY²−16Y³.
Its discriminant is 8356/4=2089, now inside the table. The original primitive line is (X,Y)=(2t,1−t); as t is even, gcd(2t,1−t)=1. This primitivity check is essential: a rational determinant-half change does not give a universal integral equivalence.

Put H(U,V)=2U³+3U²V−5UV²−2V³. Then J(U−2V,−U+V)=H(U,V), a unimodular substitution, and therefore
 H(−2,−t−1)=J(2t,1−t)=2F_7(t,1)=16P_7(s).
The source table's entry (2,3,−5,−2), D=−2089, lines 7627–7649, contains no primitive solution with U=−2 and V<−1, or the simultaneous negative of such a point: the only U=−2 value of V is positive, and the only U=2 entries have V=−7 or 1. Thus t>0 impossible. This is a genuine change of integral lattice reducing the discriminant by four; no finite modular sieve detects the same obstruction.

Together both b=7,13 have no positive integer s solving P_b(s)=2^k for any k>=0. Combined with Weil's descent theorem for odd b and b≠69, neither b can give a proper divisor 1+Tu in the Fermat setting. Whole quartic is divisible by 3 and exceeds 3, so cannot be a prime factor. The two early rungs n=2,3 separately give gcd=1. Therefore these are TWO additional all-rung coprime skew quartic lanes (39 of the 42 eligible b now classified, 36 fully coprime and three early exceptions previously settled; b=31,55,127 remain open).

## 2. Remaining three coefficients: cube and precise dyadic-root guard

For 7<=b<=127 and s>=1,
 64s³ < P_b(s) < 64(s+1)³.
The upper gap is 128s²+(192−b)s+65>0. Hence k≡0 mod3 is impossible, with no finite-height restriction: 2^k/64 is then an exact cube whenever k>=6 (and k<6 impossible by size).

For k=3m+r, r∈{1,2}, the only possible candidate is s=floor(2^(m−2)*2^(r/3)). Its required b is the exact quotient
  (2^k−64s³−64s²+1)/s.
Successive exponents k→k+3 double the real cube root, so the floor update is either 2s or 2s+1, selected by a single exact cube comparison. No enumeration of integer s or floating approximation is required. Replay below verifies all admissible k<=24000 (15,996 exact candidate exponents) for the remaining b=31,55,127. None survives; this finite bound is not a global exclusion.

For larger k the real root lies only O(1/s) away from s+1/3, after expanding (s+1/3)^3: P_b(s)/64=(s+1/3)^3+(b/64−1/3)s−(1/64+1/27). Thus the remaining problem asks for an unusually close dyadic approximation to 2^(r/3) at a specific affine offset, alongside the exact quotient. The global Thue–Mahler strategy still applies, but the reduced discriminant magnitudes 19679,130151,1823231 are beyond the cited complete table. An actual integral-point computation on the two parity curves per b would be an alternative: for odd k use y²=x³+8x²+b x−8, x=8s and y=2^((k+3)/2); for even k use y²=x³+16x²+4b x−64, x=16s and y=2^((k+6)/2). Those integral-point enumerations are not claimed completed here.

## Archive routes

* [July binary forms/tournament discriminant dictionary THM-1800](https://github.com/eliottcassidy2000/math/commit/155aa2c595da4792e73d62ba75d22de7156b178d): distinguish the discriminant from the marked coordinate chart. Here an honest determinant-half integral descent moves the problem into an existing complete database.
* [August three-slot resultant invariant](https://github.com/eliottcassidy2000/math/blob/c5cd354fb2ce38481fccee85b0f68cf27c503132/01-canon/theorems/THM-3028-three-slot-resultant-invariant-for-weight-sequences.md): a marked line through a cubic is an exact intersection constraint, not a marginal root count. The transformed primitive line is decisive here.
* [August compact tight-witness versus measure-zero audit](https://github.com/eliottcassidy2000/math/commit/4f6df43d821c9f36083cb8a339181e9622454e0a): exclusion of a positive-measure region does not prove the last discrete witnesses absent. The dyadic rational local aliases likewise require an actual global integral solution test.

This proof does not establish the number of Fermat primes. It adds a two-lane global exclusion to the project, with external completeness explicitly attributed.

## Exact cube-root replay for the three open coefficients

```js
const bs=[31n,55n,127n],lim=24000;let hits=[],count=0;
for(let k0=7;k0<=8;k0++){let s=1n,p=1n<<BigInt(k0-6);for(let k=k0;k<=lim;k+=3){if(!(s**3n<=p&&(s+1n)**3n>p))throw Error('cube root');let v=64n*p-64n*s**3n-64n*s*s+1n;if(v%s===0n&&bs.includes(v/s))hits.push([String(v/s),k,String(s)]);count++;p*=8n;let z=2n*s+1n;s=z**3n<=p?z:z-1n}}
console.log({lim,count,hits});
```
