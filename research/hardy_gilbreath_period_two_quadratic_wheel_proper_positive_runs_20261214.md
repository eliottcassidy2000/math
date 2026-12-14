# Period-two increasing difference runs: the exact quadratic prime wheel

[Littlewood's top-gap mismatch floor](https://github.com/eliottcassidy2000/math/blob/ef03868fe743190a1bef092d6906d355269f5065/research/gilbreath_actual_gap_wheel_period_obstruction_and_quadratic_barrier_20261214.md) exploits that a nonconstant affine function covers an entire prime field. The quadratic example there produces a constant first fold; here the first fold genuinely alternates, yet the second fold can stay at any prescribed **positive** height. The shared-phase wheel viewpoint follows [Euler's correlated two-hole filter](https://github.com/eliottcassidy2000/abstract-structures/blob/92bcf35676ce06c42e948df4f4d41697bb13e333/cards/marked-ray-escape/gilbreath-affine-two-hole-wheel.md).

## Exact all-primes criterion

Take the infinite increasing half-gap tape g_(2r)=a+rd, g_(2r+1)=b+rd with a≥1, a<b<a+d, and d>0. The offsets of the proposed odd primes split into two quadratics
```
F_0(r)=2d r² + 2(a+b−d) r,
F_1(r)=2d r² + 2(a+b) r + 2a.
```
The union of their values is the correct wheel test; neither quadratic alone detects every obstruction. At odd p dividing d, both have the same linear coefficient 2(a+b); they omit a residue iff p divides a+b (then just two constants remain). For p not dividing d, complete the square. The images are translates of 2d times the set Q of squares including zero. Their center difference is δ=a−b+d/2. If δ=0 they are identical and omit residues. Otherwise with χ the quadratic character, and η=δ/(2d), the exact number of omitted residues is
```
[p−3+χ(η)+χ(−η)]/4.
```
To see this, normalize the two centers to 0 and η. Expand (1−χ(y))(1−χ(y−η))/4 and sum over y. The paired character sum is −1: the corresponding split hyperbola has p−1 points, by parameterizing (x−z)(x+z) at a nonzero fixed value. Remove the two endpoint contributions at 0 and η, which are not true omissions, to obtain the formula.

Consequently the infinite offset family is admissible precisely when all of these hold:
- Every odd prime dividing d divides a+b.
- If 3 does not divide d, then 2(a−b)+d≡0 mod 3.
- If 5 does not divide d, then [2(a−b)+d]/(4d) is zero or a square mod 5.

At p≥7 not dividing d there is always a hole. At 2 all offsets are even. This classifies the infinite template's local admissibility, not how many consecutive-prime packets occur. A sufficiently long *finite* packet containing p values in each phase inherits any failure of the template at p, assuming the packet is above p; shorter packets can avoid it.

## Proper multiples, not just literal zeros

Put u=b−a and v=d−u. The first fold Dg alternates u,v; the second fold D²g is |u−v| everywhere. To prescribe k>0, take d>k with d≡k mod 2 and divisible by 15, for instance d=5·3^j for odd k or d=10·3^j for even k with j large. Choose u=(d−k)/2, b=a+u and 2a+u≡0 mod 15, possible since 2 is invertible. The criterion gives admissibility for every finite prefix. Thus even a *nonconstant* first fold can coexist with an arbitrarily long proper-positive divisibility run at the second fold on admissible packets. For every odd prime q take k=q if the aim is a simultaneously odd run of positive multiples of q. Dickson's conjecture, applied after using fresh auxiliary primes in CRT to eliminate all skipped offsets, would realize arbitrary fixed prefixes on actual consecutive primes. This is not an unconditional arbitrary-run theorem. It says local admissibility alone cannot disprove them.

Among strictly positive unequal alternating increments, d=5 is the least admissible mean drift per two positions (the mean increment is d/2). For d≤2 no two unequal positive increments exist; d=3 forces {1,2}, yielding a nonsquare center displacement mod 5, and d=4 forces {1,3}, yielding unequal centers mod 3. The pair a=2,b=3,d=5 is admissible. The actual consecutive-prime witness below realizes six half-gaps of it, giving four successive positive 3s at D²g:
```
26234983, 26234987, 26234993, 26235007, 26235023, 26235047, 26235073
```
A sieve through 30,000,000 found it; the replay certifies every integer in its finite span. Because g is already half the first-prime-gap row, D²g is the half-normalized *third* difference of the primes. The prime-2 wall and uniform growing-depth run bounds are separate.

## Larger periods: the wheel is still finite away from the drift factors

If g_(rP+s)=a_s+rd with P phases, summing gives quadratics with common leading coefficient A=Pd, centers c_s obtained by completing squares, and prime-to-A images c_s+A Q. Deduplicate to h≤P centers. For p not dividing A, expand the product of the h nonresidue indicators; the [Weil quadratic-character estimate](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) bounds the sum for each nonempty J by (|J|−1)√p, since the roots are distinct. The product (1−χ)/2 has spurious weight at centers at most h/2 total. Thus the omitted count is at least
```
p/2^h − (h/2−1+2^(−h)) √p − h/2.
```
In particular all p>(P·2^P)^2, with p∤Pd, have a hole. For primes dividing Pd use the actual linear or constant phases; only finitely many remain. The period-two formula above is sharper and uses only the elementary split-hyperbola count.

## Replay

The finite wheel criterion and the prime fixture were checked in 15,795 residue cases plus trial division of the whole span.

```js
const mod=(x,p)=>(x%p+p)%p;
const qr=(x,p)=>Array.from({length:p},(_,i)=>mod(i*i,p)).includes(mod(x,p));
function offsets(a,b,d,p){const S=new Set();for(let r=0;r<p;r++){const n=2*d*r*r+2*(a+b-d)*r;S.add(mod(n,p));S.add(mod(n+2*a+2*d*r,p));}return S;}
function allow(a,b,d,p){
 if(d%p===0)return (a+b)%p===0;
 const h=mod(2*(a-b)+d,p);
 if(p===3)return h===0;
 if(p===5){const inv=Array.from({length:p},(_,i)=>i).find(i=>mod(4*d*i,p)===1);return qr(h*inv,p);}
 return true;
}
let checks=0;
for(const p of [3,5,7,11,13,17,19])for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let d=0;d<p;d++){
 if(allow(a,b,d,p)!==(offsets(a,b,d,p).size<p))throw Error([a,b,d,p]);checks++;
}
const Q=[26234983,26234987,26234993,26235007,26235023,26235047,26235073];
function prime(x){if(x<2)return false;for(let q=2;q*q<=x;q++)if(x%q===0)return false;return true;}
const L=[];for(let x=Q[0];x<=Q.at(-1);x++)if(prime(x))L.push(x);
if(L.join()!==Q.join())throw Error("consecutive");
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const g=Q.slice(1).map((v,i)=>(v-Q[i])/2);
if(g.join()!=="2,3,7,8,12,13"||D(g).join()!=="1,4,1,4,1"||D(D(g)).join()!=="3,3,3,3")throw Error("gap");
console.log(checks);
```

## Conditional actual-run upper bound: GRH cuts off any fixed-period quadratic template at log² X

This is a different assertion from Dickson's fixed-length existence. Fix a period P and coefficient bound X^C, with X the first prime of the packet. A phase of a quadratic gap template has actual labels f(r)=A r²+B r+X; take the phase containing the first prime. Assume A is a nonzero integer and |A|,|B|≤X^C. Under GRH for the Dirichlet L-functions of the fields below, the number of successive turns that can consist of primes is O_C(log² X), uniformly in A,B. Consequently the full P-phase packet has length O_C(P log² X). This only controls the exact polynomial template, not all parity or divisibility runs.

Let D=B²−4AX and R=rad(2|A|), the positive squarefree product of its prime divisors. Form E=Q(√D,√(−R)), interpreting D=0 or square D as a trivial first field. This is abelian of degree at most four. Its discriminant is bounded by a fixed power of (2+|D|)(2+R): for degree four use the product of the three quadratic conductors, each ≤4 times the absolute squarefree radicand. Since R is even, every prime dividing 2A ramifies in Q(√(−R)), hence cannot split completely in E. The conditional small-prime theorem of [Bach and Sorenson, Explicit bounds for primes in residue classes](https://www.ams.org/mcom/1996-65-216/S0025-5718-96-00763-6/S0025-5718-96-00763-6.pdf) supplies a prime p≪(log |disc(E)|)^2 splitting completely. Then p is odd, p∤A, and D has a square root mod p (trivially if D=0 or square). Therefore f has a root mod p. With p successive turns the actual phase contains that zero label, which is composite once X>p. The original offsets are increasing in the prime-gap model, so every label is ≥X. For sufficiently large X the inequality X>p follows from the coefficient bound. For fixed P the stated template coefficient condition holds automatically when the first O(P) labels lie in a fixed multiple of X.

Thus the odd quadratic wheel's admissibility is compatible with a conditional polylogarithmic maximum run for the exact template. Admissibility lets the input translate vary and says nothing about how far out a translate realizing a given length must be. This is not Cramér's prime-gap bound or a conditional result for all runs of the same folded color.

### Fixed-degree polynomial packets

The same cutoff holds under the corresponding GRH for every fixed degree n≥1 and polynomially bounded integral coefficients. For a phase f(r)=A r^n+…+X, adjoin its splitting field and Q(√(−rad(2|A|))). The degree is at most 2n!. Its discriminant is X^{O_(n,C)(1)}: A times each distinct root is an algebraic integer by substitution in f, with all conjugates polynomially bounded. A primitive generator is a linear combination of those integers and √(−rad(2|A|)) with bounded integer coefficients depending only on n: on a large enough fixed grid the finitely many equal-conjugate hyperplanes cannot cover the grid. Its monic polynomial discriminant, the product of bounded conjugate differences, bounds the field discriminant. A prime splitting completely in the enlarged field does not divide A; reducing any scaled root in F_p gives a root of f after division by A. The log-square form of [effective Chebotarev](https://deepblue.lib.umich.edu/bitstream/handle/2027.42/46605/222_2005_Article_BF01390234.pdf?sequence=1#page=2) gives the same composite-label argument. This handles exact cubic and quartic packets as well as quadratic phases. The hypothesis is on actual integer labels, not merely on one folded color or its residues.
