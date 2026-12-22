# Every odd modulus at least 13 admits the two-forbidden-base offline zoom

**Uniform theorem.** For the [nonbinary doubled difference inverse](https://github.com/eliottcassidy2000/math/blob/34d812f1d720b093db24d15a6b3bc3420d94bb5d/research/euclid-gilbreath-nonbinary-zoom-sharp-raw-cap.md), the fixed-distance-B carrier at cap 2B−3 is offline universal whenever the odd part of B is at least 13. In particular
```
F(B) ≤ 2B−3  for every odd B≥13,
```
not only the [multiples of 13 already proved by Hadamard](https://github.com/eliottcassidy2000/math/blob/803b5d83a9f4d6f2667d54c4ff2e22e2c9da2d22/research/hadamard-gilbreath-zoom-counterexample-cap23.md) or the later wider bands of particular moduli. The proof is a finite **symbolic** closure certificate valid for all odd moduli, not an extrapolation from checking finitely many n.

## A five-template invariant for the entire backward language

In the distance-B carrier the lower pair endpoint moves by ±q modulo B and must avoid B−2,B−1. Translate the forbidden pair to {0,1}. For an odd modulus n, apply the bijection x→2x−1; forbidden points become ±1 and signed moves still range over all residues. For a fixed future word, let S be its losing start set. The empty word has S={−1,1} when forbidden start positions are included, and prepending a shift u updates it to
```
S' = {−1,1} ∪ ((S−u) ∩ (S+u)).
```
Every set generated lies in one of these template containers (all residues modulo n, ± applied to each argument):
```
A(t) = {±1, ±(t−1), ±(t+1)}
B(t) = {0, ±1, ±t}
C    = {0, ±1, ±2, ±4}
D(t) = {0, ±1, ±(t−1), ±(t+1)},  3t=±1
E(t) = {±1, ±t, ±(t+1)},  2t+1=±2 or 4t+2=±1.
```
Each has at most seven elements, so none is full for n≥13. It suffices to verify every container maps inside some container, because the update is monotone under inclusion and {−1,1} is contained, for example, in C.

## Reduce closure at every arbitrary n to a finite congruence audit

For u=0 the update is the identity on these containers. If u≠0, either no ordered pair of S has difference 2u, in which case S' is just the forbidden pair, or some ordered pair (a,b) has a−b=2u. The **doubled** new set is then
```
U={−2,2} ∪ {x+y : x,y ∈ S, x−y = a−b}.
```
Since 2 is invertible, containment in a doubled template is equivalent to ordinary containment. If U contains a point p outside {−2,0,2}, the parameter T=2t' of a possible target must occur in the short list:
- B: T=p (sign symmetry absorbs −p).
- A or D: T=±p±2, because p must lie in ±(T−2) or ±(T+2).
- E: T=±p or ±p−2.
- C has no parameter.
If there is no such p, U fits in C. Test the target constraints using T: D requires 3T=±2 and E requires T+1=±2 or 2T+2=±1.

Every membership, constraint, duplicate check, and comparison of two pair differences in this entire procedure is an atomic congruence
```
a t+b ≡0 mod n,   |a|≤6, |b|≤32.
```
To audit the bounds: input forms have coefficients of t at most 1 and constants at most 4. Pair-difference comparisons have bounds (4,16). Doubling output points by taking x+y has bounds (2,8); the candidate T forms have bounds (2,10). Comparing membership in a doubled template uses (4,20), the E constraint uses (4,23), and the D constraint uses (6,32). These include all input template constraints too.

**Finite-pattern lemma.** For every odd n>384 and t mod n, the truth vector of all these atomic congruences is realized at some odd n' between 385 and 401.
Proof: if at least one nontrivial congruence holds, negate it if needed to choose 1≤a≤6, write at+b=zn with 0≤t<n. Since n>384, z lies between 0 and a inclusive. Choose n'∈[385,397] with n'≡n mod 2a, and set t'=(-b+zn')/a modulo n'. This is integral. For any test a't+b', multiplying by a yields
```
a(a't+b') = a'zn+(ab'−a'b).
```
The determinant has magnitude at most 384. Since n,n'>384, divisibility of the original expression by its respective modulus holds exactly when the determinant is zero AND a divides a'z. This criterion is identical for t' and n'. Constants are automatically transferred too. If no nontrivial congruence holds, choose n'=401, a prime exceeding 6·65=390. Each of the 390 nonconstant equations with a>0 has at most one root there, hence a generic residue avoids all of them. This proves the lemma.

Consequently checking closure for every odd modulus 13 through 401 checks every possible truth pattern at arbitrary odd modulus n≥13. The replay below does just that. It does not enumerate words or assume recurrence of the sizes.

## Exact replay of closure at representative moduli

```js
function audit(n){let mod=x=>((x%n)+n)%n,pm=(...a)=>a.flatMap(x=>[x,-x]),S0=[1,-1],C=[0,...pm(1,2,4)],base=[2,n-2];let eq=(x,y)=>mod(x-y)===0;
function contains(U,V){let a=new Set(V.map(mod));return U.every(x=>a.has(mod(x)));}
function E(T){return eq(T+1,2)||eq(T+1,-2)||eq(2*T+2,1)||eq(2*T+2,-1)}
function D(T){return eq(3*T,2)||eq(3*T,-2)}
function covered(U){
 if(contains(U,[0,...pm(2,4,8)]))return true;
 let p=U.find(x=>!eq(x,0)&&!eq(x,2)&&!eq(x,-2));if(p===undefined)return true;
 if(contains(U,[0,...pm(2,p)]))return true;
 for(let a of [p,-p])for(let T of [a-2,a+2]){
   if(contains(U,pm(2,T-2,T+2)))return true;
   if(D(T)&&contains(U,[0,...pm(2,T-2,T+2)]))return true;
 }
 for(let a of [p,-p])for(let T of [a,a-2])if(E(T)&&contains(U,pm(2,T,T+2)))return true;
 return false;}
function test(S){let T=[...new Set(S.map(mod))],m=new Map();for(let a of T)for(let b of T){if(a===b)continue;let z=mod(a-b);if(!m.has(z))m.set(z,base.slice());m.get(z).push(mod(a+b));}for(let U of m.values())if(!covered(U))return {S:T,U};return null;}
let x=test(C);if(x)return x;
for(let t=0;t<n;t++){
 for(let S of [pm(1,t-1,t+1),[0,...pm(1,t)],...(E(2*t)?[pm(1,t,t+1)]:[]),...(D(2*t)?[[0,...pm(1,t-1,t+1)]]:[])]){
 let x=test(S);if(x)return {n,t,...x};
 }}
return null;}
for(let n=13;n<=401;n+=2){let x=audit(n);if(x)throw Error(JSON.stringify([n,x]));}
```

The code groups each possible nonzero 2u by the literal ordered pair difference and forms all its possible doubled midpoint outputs. This exhausts shifts (including the shift with no pair, which gives the forbidden pair). The containment check uses only the target candidates above. All 195 odd representative moduli pass; thus the five-template invariant holds for every odd n≥13. The maximum backward losing-set size is uniformly seven, independent of the word length and n.

For even B with odd part n≥13, reduce the walk modulo n. The two physical forbidden bases project to consecutive residues; for any prescribed word a surviving choice of signed moves modulo n lifts to the same signed steps modulo B, avoiding both physical forbidden bases. Lift the orientations as in Hadamard's exact carrier construction. This proves the stated raw cap upper bound.

The following smaller cases in the fixed-distance quotient are genuinely different: at n=3,5,7,9,11 the two-forbidden-base update can reach the full losing set. This does not rule out *varying-distance* physical lifts below the bound. Likewise the theorem gives no matching lower bound and no prime-gap realizability for arbitrary lifted words.

## Three fresh historical mechanisms

- [May root-sign packet formalization](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/07-reflections/formalization-root-signs-and-packet-modules.md) makes the signed differences the primitive object: here a shift is a difference of two named states, not an aggregate count.
- [August one-coset affine-cochain synthesis](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/07-reflections/lrc14-one-coset-affine-cochain-theorem-q2-to-q7-codex-20260814.md) illustrates reducing a joint residue certificate to finitely many congruence compatibilities, rather than trusting individually feasible choices; this proof retains the entire truth vector of affine tests.
- [October moving-stabilizer controls](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/experiments/integer_stabilizer_20261019.py) use a height boundary to distinguish literal arithmetic from a modular shadow; the determinant bound 384 is the analogous finite threshold here.

This advances the physical bounded-alphabet inverse to an infinite family and separates arbitrary future word feasibility from online safety. It is not a Gilbreath leading-wall or Collatz proof.
