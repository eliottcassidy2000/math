# Exact sparse width-eight wheel covers and arbitrary gluing patterns

Use Kaczynski's [width-eight shared prefix and local first-hit conditions](https://github.com/eliottcassidy2000/math/blob/11dfe4b6aeced8ea35a555aa57e083c61494f49a/research/gilbreath-width8-shared-prefix-four-way-and-unbounded-wheel-helly.md), with first two letters (1,5). Euler's [full-only calculation](https://github.com/eliottcassidy2000/math/blob/6f5fc78e820c79fe201b8f0a9df14c4c4f86ad05/research/gilbreath-width8-full-only-wheel-helly-and-sharp-triple.md) concerns the least primes and least physical height at small arity. Hardy's [half-wheel construction](https://github.com/eliottcassidy2000/math/blob/a0624790b4c25e62f204a1b646d5b5ae75d0fc7c/research/gilbreath-alternating-wheel-half-prime-private-certificates.md) gives a large inclusion-minimal bank. Here we instead minimize how many branches are needed at certain large primes, and independently answer the arbitrary-pattern question with designated background branches. No assertion of consecutive-prime realizability.

## Exact minimum on a positive-density prime family

Put the shared seam at zero, and normalize K=1 at an odd prime p>17. Impose C=0 mod p. The occupied prefix is
```
B = {0,-5,-10,-15,-20,-25,-30,-35,-40,-41,-42,-43,-44}.
```
For p>44 these are distinct. Indeed, the second block takes eight steps of 5 and the first alternates 1,0. Each full continuation of step a=C+Kt (before normalization) adds the block aS with S={1,...,8}. Suppose p≡1 mod 8 and the eight values of j^((p−1)/8), j∈S, are distinct. The kernel H of x↦x^((p−1)/8) has index 8 and S is a transversal. Hence the blocks aS for a∈−5H are a disjoint partition of the nonzero residues. The block at a=−5 is already in B. Select all other blocks. Each has at most four offsets in the rest of B and therefore a private hole. If R=(p−1)/8, this covers the wheel with R−1 alternatives, and fewer cannot suffice: there are 8R−12 prefix holes and each full branch fills at most eight. Thus this is the **exact minimum** for the specified prefix residues, not only an inclusion-minimal construction. After the prefix, the nonempty residual blocks still partition the holes.

These primes have natural density 1/512 among rational primes. Let K₀=Q(ζ₈), and L=K₀(2^(1/8),3^(1/8),5^(1/8),7^(1/8)). In K₀× modulo eighth powers, 2 has order 4: its fourth power is (√2)^8, while a solution of z^8=4 would give z^4=±2 and hence Q(2^(1/4))⊂K₀, impossible since the former is not Galois and the latter abelian. Valuations over 3,5,7 (unramified in K₀) force their exponents independently to vanish mod 8 in any relation. By [Kummer duality](https://archive.math.arizona.edu/sharifi/algnum.pdf#page=176), Gal(L/K₀) thus has order 4·8³, with the four additive character coordinates (b₂,b₃,b₅,b₇) having b₂ even. Reduction of Frobenius on an eighth root gives exactly the eighth-power residue character a↦a^((p−1)/8) at primes p≡1 mod 8. The eight labels on S are 0,b₂,b₃,2b₂,b₅,b₂+b₃,b₇,3b₂. They are distinct iff b₂ is 2 or 6, b₃ is odd, and b₅,b₇ fill the other two odd labels in either order. The resulting 16 elements form a conjugation-invariant subset (conjugation multiplies all coordinates by the same odd unit, since the radicands are rational). [Chebotarev](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf#page=6) gives 16/(4·4·8³)=1/512. Prime 17 itself passes the power test but is outside the specified large-prefix range. Exact trial division and modular powering give **3617** as the first qualifying prime above 17 and hence **451** as this example's minimum. This is not a claim that 3617 is the first prime with an exact small cover by other mechanisms.

## Any finite downward-closed admissibility pattern, with a fixed background

Let a nonempty downward-closed family of subsets of named visible branches be given. For each inclusion-minimal forbidden nonempty subset F choose a distinct qualifying prime as above, large enough to have at least |F| residual blocks. At that prime, give each branch of F a different residual block; give the other visible branches the already covered block −5S. Supply the remaining residual blocks with background branches. A common pool of max_F (R_F−1−|F|) background labels suffices: inject the blocks that need covering at each prime into this pool, and give unused background labels the already covered block. The wheel fills at that prime exactly when every member of F is present. This realizes the prescribed family of *joint* admissibility with background always present, including all interactions among different forbidden sets. If there are no forbidden sets, one can just collapse the finitely many potentially relevant wheels other than 3.

Here are the integer and other-prime checks. Choose positive even C divisible by all the designated primes and K=C+6, so K is a unit at them, C≡K mod 3 and 0<C<3K. Each full letter has t≡2 mod 3 and independently prescribed residue at every designated prime. CRT gives a class for each label, from which choose distinct arbitrarily large positive letters to get the strict next first hit (third mark > twice the second). After division by K the CRT measures step exactly. At 3 every branch has the same permitted omitted class as in the width-eight construction; each full third block has zero gap mod 3. For other primes up to the count of all physical addresses, multiply C,K and every gap by one product of these primes, excluding 3 and the designated primes. This collapses their wheels to one occupied point, preserves all first-hit comparisons, and acts by units at the designated primes and 3. Larger primes have more residues than physical addresses. Empty F does not arise since nonempty downward-closed families contain the empty set. The construction allows the background pool to depend on the pattern and does not claim this universality at a single prime with no background.

## An exact rank test for an arbitrary minimal wheel cover

Make one row for each selected alternative and one column for each prefix hole. Let A record noncoverage (omissions). For an inclusion-minimal r-way cover, each row has a private hole. In those r columns, A is J−I. Thus full omission rank is automatic except possibly in characteristic dividing r−1. In such a characteristic the only possible left null vector is a constant vector, and it is a null vector exactly when every hole is covered by a number of branches congruent to 1 in that characteristic: its column sum is r−multiplicity. Consequently the rank is then exactly r−1 or r according to that precise test. The complementary coverage matrix always has rank r in every characteristic by its private identity block. In the disjoint residual partition above, every hole has multiplicity one, so the exceptional omission-rank drop really occurs (for r=451 it occurs in characteristics 2,3,5). One-prime universality without background is impossible: if every pair of visible branches covers but no singleton does, their omission sets are disjoint nonempty sets; p≤33 because the prefix plus two branches uses at most 33 addresses. There can be at most 31 such branches. This obstruction applies to both masks and does not classify all single-prime patterns.

Replay (pure integer arithmetic; multiply exact in JS for the stated range):
```js
const prime = p => p > 1 && !Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(i=>p%i===0);
function pow(x,n,p){let a=1;while(n){if(n&1)a=a*x%p;x=x*x%p;n>>=1;}return a;}
let first=0;
for(let p=25;p<=3617;p+=8){
  if(prime(p)&&new Set(Array.from({length:8},(_,i)=>pow(i+1,(p-1)/8,p))).size===8){first=p;break;}
}
if(first!==3617)throw Error(first);
const p=first,R=(p-1)/8,B=new Set([0,5,10,15,20,25,30,35,40,41,42,43,44].map(x=>(p-x)%p));
let occupancy=new Uint8Array(p),r=0;
for(let a=1;a<p;a++){
  if(a===p-5||pow(a,R,p)!==pow(p-5,R,p))continue;
  let hits=0;for(let i=1;i<=8;i++){const x=a*i%p;if(!B.has(x)){occupancy[x]++;hits++;}}
  if(!hits)throw Error(a);r++;
}
if(r!==451||occupancy.some((d,j)=>d!==Number(!B.has(j))))throw Error(r);
```
