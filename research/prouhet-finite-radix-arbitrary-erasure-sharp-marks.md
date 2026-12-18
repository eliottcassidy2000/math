# Sharp Prouhet switch counts after arbitrary erasures on any finite set of radices

For moments through degree six, any **nonempty finite** prescribed set of integer radices b≥2 and any f≥0, the exact minimum mark budget to retain gcd (b−1)^7 after up to f erased switches simultaneously at all those radices is

    128(f+1)+14.

Thus two erasures cost 398 marks. More generally this argument gives 2^(d+1)(f+1)+2(d+1) in any degree d≥1 admitting a disjoint size-(d+1) ideal moment identity with distinct sites on each side. A fixed all-radix bank for arbitrary f is not claimed. The known [all-radix sixth-moment pair](https://github.com/eliottcassidy2000/math/blob/2cf3c73f7099eb85245e7375d1e889fd118c723d/research/riemann-prouhet-sharp-sixth-moment-142-mark-library.md) and [one-erasure triple](https://github.com/eliottcassidy2000/math/blob/0a2f988a9d14c30efa32aab4d2d8cd00d9d78c46/research/prouhet-sharp-sixth-moment-switches-with-prime-field-resultants.md) are stronger in radix scope at f=0,1.

## Lower bound even at a single radix

Write P(z) for any nonzero ±1/0 switch polynomial and Q(z)=P(z)/(z−1)^7. The moment conditions imply this division over the integers, by converting powers to falling factorials. If P(−1)=0, then z+1 divides Q(z); a bank all of whose templates do this cannot have gcd one for the divided jumps at b≥2. Otherwise 128 divides the nonzero value P(−1), so this switch has at least 128 marks.

No single switch can have divided jump ±1 at a fixed b. For b≥3, orient it either way. If its top exponent is M≥8, its leading term dominates all possible lower terms, giving |P(b)|≥[b^M(b−2)+1]/(b−1)>(b−1)^7. If M≤7, it has at most eight marks, contradicting the mandatory 128 when Q(b)=±1. At b=2, interpret the positive and negative supports as two integers, with the same Hamming weight. If the difference is one, adding one changes just the trailing ones and the next zero. Equal weight forces exactly one trailing one; since the supports are disjoint the entire supports are then {1} and {0}, violating moment one. Thus another template is needed. Its two equal-size sign supports each have at least seven positions by Newton's identities. This proves 128+14 as a lower bound. The same argument works for the lower bound 2^(d+1)+2(d+1) at any fixed radix and any d≥1, using M≥d+2 in place of M≥8.

With f erasures one needs f+1 parity-imbalanced switches, otherwise erasing them all leaves only jumps with the extra common divisor b+1. One also needs at least f+2 total switches, otherwise one can leave a lone switch, just ruled out for any radix. If exactly f+1 are parity-imbalanced, the additional switch costs at least 2(d+1) marks. If more are parity-imbalanced, the extra one already costs 2^(d+1)≥2(d+1). These arguments apply even to a bank constructed after the radix is known, provided it is fixed before the erasures.

## Uniform construction on any prescribed finite set B

Take a small ideal switch P with 2(d+1) marks and quotient Q. Its value is nonzero at b≥2 because the top ±1 digit of P dominates all lower terms. Pick (f+1)d pairwise distinct odd primes strictly above every prime divisor of the finitely many Q(b), b∈B. Choose them greedily so within each of the f+1 groups, each next prime exceeds the running sum, starting the group with step 1. Each group of d+1 odd steps then gives a product ∏(1−z^s) with 2^(d+1) distinct signed subset sums. Its divided jump is, up to sign, the product of the geometric sums [s]_b. A prime p dividing [s]_b for prime s either equals s (if b=1 mod p) or sees multiplicative order s (if b≠1 mod p). Thus p≥s; none of the prime divisors of Q(b) can interfere. Different large products also have coprime divided jumps at every radix, because their sets of prime step orders are disjoint. If b=1 mod p then common divisibility would require two distinct steps both equal p; otherwise b would have two distinct prime orders. Every surviving pair works, and at least two survive. No prime estimates are used.

The bank counts stencil marks separately and allows their positions to overlap. Translating all surviving supports away from zero multiplies all jumps by a common power of b, so an arbitrary-erasure disjoint writable variant cannot be inferred by shifting supports apart. Under that layout constraint and f≥1, some erasure removes the unique possible switch touching position zero and leaves the unwanted factor b. This distinction does not apply if one only tests wheels coprime to b.

## Exact degree-six replay

The small switch uses the ideal signed reflection A=(30,40,55,−6,−19,−49,−51) versus −A, shifted by 55. The reflection method is described in [Borwein, Lisoněk and Percival, §1.1](https://www.daemonology.net/papers/pte.pdf). The replay builds three 128-mark templates simultaneously for b=2,7,10,15,16 and verifies all pairs of divided jumps at all five radices. Base 7 also accommodates the [fixed Armstrong suffix 113₇](https://github.com/eliottcassidy2000/math/blob/39d7ecfa336e945fa372f45ccd0ebd03d1857085/research/littlewood-narcissistic-prouhet-exact-twin-wheel.md) on wheels coprime to the radix; no claim is made about primes with that suffix.

```js
const X=[30,40,55,-6,-19,-49,-51];
if(new Set([...X,...X.map(x=>-x)]).size!==14)throw Error("marks");
for(let k=0;k<=6;k++)if(X.reduce((z,x)=>z+BigInt(x)**BigInt(k)-BigInt(-x)**BigInt(k),0n))throw Error(k);
const A=[30,40,55,-6,-19,-49,-51], radices=[2n,7n,10n,15n,16n];
function abs(a){return a<0n?-a:a;} function gcd(a,b){while(b)[a,b]=[b,a%b];return abs(a);}
function prime(p){if(p<2)return false;for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;}
const Q=b=>A.reduce((s,a)=>s+b**BigInt(55+a)-b**BigInt(55-a),0n)/(b-1n)**7n;
const L=[],used=new Set();
for(let j=0;j<3;j++){let T=[0,1],steps=[1];for(let s=3;steps.length<7;s+=2){
 if(used.has(s)||!prime(s)||!radices.every(b=>gcd(Q(b),(b**BigInt(s)-1n)/(b-1n))===1n))continue;
 const C=T.map(t=>t+s);if(C.some(t=>T.includes(t)))continue;T=T.concat(C);steps.push(s);used.add(s);
 }if(new Set(T).size!==128)throw Error();L.push(steps);}
for(const b of radices){const F=[Q(b),...L.map(S=>S.reduce((r,s)=>r*((b**BigInt(s)-1n)/(b-1n)),1n))];for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++)if(gcd(F[i],F[j])!==1n)throw Error([b,i,j]);}
console.log(L);
```

## Historical crosswalk

- [May fixed-point-free tiling buckets](https://github.com/eliottcassidy2000/math/blob/b75f47140675e5e097d22ca570bf76858781210c/01-canon/theorems/THM-350-finite-unordered-bucket-balance-layer.md): the ordinary involution forces even cardinality. Here mod 2 alone would lose the cost; evaluating the full moment divisibility at −1 forces a power-of-two parity deficit after erasures.
- [August double resultant seams](https://github.com/eliottcassidy2000/math/blob/ca721956d08b9e475c32c35f30180537590b0390/01-canon/theorems/THM-3994-double-resultant-collision-separates-two-address-and-length-two-seams.md): the eliminant can forget how a collision is seen. Here a nonunit resultant need not have an integer radix witness, and two disjoint bad *prime sets* alone do not rule out two defeats at one radix (CRT can combine them). The construction instead makes every retained pair coprime individually.
- [November hyperelliptic kernel inverse-pair trace](https://github.com/eliottcassidy2000/math/blob/1ddc02afc7ce8769797d4868a17eea43b7a26d5e/05-knowledge/results/hyperelliptic_kernel_catalan_20261129/README.md): a root can require a larger field than its folded label. For the finite-base bank the actual obstruction is even narrower: an exact prime order at one of a finite list of evaluated scalars. This makes the greedy avoidance possible but does not bound prime carriers or the leading Gilbreath wall.
