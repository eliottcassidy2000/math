# The sharp square-join threshold holds on every rung

The [published sharp 31–32 certificate](https://github.com/eliottcassidy2000/math/blob/d41dea6f66a21edef3e2906b5ac249781957bf41/research/collatz-shared-square-joins-sharp-32-pell-survivor.md) excludes a pair of fresh smaller raw-square rivals of lengths at most 31 for all k≥7, and constructs two length-32 witnesses for k=7. The very same two reverse tapes give infinitely many witnesses on **every** rung n=8^k m−5 with k≥7, m≡1 mod 8. More strongly they realize *every finite parity continuation available on that rung*. On each single fixed rung k≥12, the original seed can have arbitrarily late first drop, with that drop still certified finite and both fresh rivals already present at its first two landings. These are raw-square/rival certificates, not universal Collatz descent.

## Hold both odd-place tape constraints fixed

Use the published constants A=14755320499, D=6973568802, C=92064214136, E₀=1396758314638357, M=((5,4),(6,5)), (x(E),y(E))=M^E(2,1), and B(E)=(D x(E)^2+C)/A=n+5. Put L=5716513482686883522 and E_j=E₀+Lj. Exact modular powering gives M^L=I modulo A·3^20. Consequently on this progression B(E_j) is integral, retains the same B residue modulo 3^20, and satisfies both tapes' ternary requirements. No primality assumption on A is needed. At B≥10^100 the already published positive, smaller, nonrepeating and fresh tape checks then apply unchanged. The two raw squares are the actual Pell coordinates squared, not local approximations.

## Fill the common dyadic register

For a positive even d with r=v₂(d), write M^d=((a,2b),(3b,a)). Then v₂(b)=r+1 and v₂(a−1)≥r+3. The starting pair for d=2 is (49,20). Doubling uses b'=2ab and a'−1=12b²; an odd power preserves the exact valuation on b and the lower bound on a−1 by expanding (a+b√6)^q. Throughout the Pell orbit x≡2 mod 4 and y is odd. Thus x(E+d)−x(E) has valuation r+2: the term (a−1)x(E) is strictly higher and 2by(E) determines it. The sum of the x's has valuation 2, so v₂(B(E+d)−B(E))=r+5, using v₂(D)=1. As v₂(L)=1 and B(E₀)≡0 mod 64, it follows that
`v₂(B(E_i)/64−B(E_j)/64)=v₂(i−j)`.
Equality of distances makes the map a permutation on every finite dyadic quotient, hence a bijective isometry of their inverse limits.

Therefore every prescribed class B≡R mod 2^s with R divisible by 64 and s≥6 lifts on one j-class modulo 2^(s−6), with arbitrarily large positive j in it. In particular B≡2^(3k) mod 2^(3k+3) gives every rung. One can also fix *any* larger prescribed dyadic precision of the marked m while retaining both old tape certificates.

## First meeting does not certify descent, even at one fixed rung

The rung fixes exactly a residue class modulo 2^(3k+3). By the standard parity-cylinder bijection, it fixes the word (110)^k001 and no later finite parity bits: after the k blocks the value is 9^k m−5≡4 mod 8. Every finite parity extension of that word corresponds to one refining residue and can therefore be realized with arbitrarily large B on the square-pair progression.

For k≥12, the multiplier after the two even steps is (9/8)^k/4>1, and all its preceding nonempty prefix multipliers are >1. Choose any number of extra consecutive odds following the fixed odd bit, then successive evens until the multiplier is first less than one. At that crossing the affine carry is a fixed finite constant for the chosen word. Pick a sufficiently large Pell lift in the resulting class; then the actual strict drop is exactly at the chosen crossing (all earlier slopes are >1 and carries are nonnegative). Since we can make the odd run as long as desired at the same k, this gives an unbounded family of finite first-drop times with the two marked joins already in the first two landings. It also gives a sequence of real escaping-height witnesses converging dyadically to −5 as k grows, but not a divergent Collatz orbit. The adjacent seeds 31 and 32 and their shared-tail calculation are a separate comparison.

## Exact modular replay
```js
const A=14755320499n, P=3n**20n, D=6973568802n, C=92064214136n;
const E=1396758314638357n, L=5716513482686883522n;
function power(e,m) {
  let [a,b,c,d]=[1n,0n,5n,2n];
  for(;e;e>>=1n) {
    if(e&1n) [a,b]=[(a*c+6n*b*d)%m,(a*d+b*c)%m];
    [c,d]=[(c*c+6n*d*d)%m,2n*c*d%m];
  }
  return [a,b];
}
function match(e,m,R) {
  const [a,b]=power(e,m), x=2n*(a+b)%m;
  return (D*x*x+C-A*R)%m===0n;
}
if(String(power(L,A*P))!=="1,0") throw Error("odd return");
for(const k of [7n,8n,9n,10n,11n,12n,20n]) {
  let j=0n, R=1n<<(3n*k);
  for(let h=7n;h<=3n*k+3n;h++) {
    const m=1n<<h;
    if(!match(E+L*j,m,R)) j+=1n<<(h-7n);
    if(!match(E+L*j,m,R)) throw Error("dyadic lift");
  }
  // j residues in order: 0, 491520, 8617984, 73629696,
  // 996376576, 4083384320, 49979575360520192.
}

```
