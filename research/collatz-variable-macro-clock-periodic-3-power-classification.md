# Genuine variable-clock Collatz factors periodic in every base: classification at modulus 3^a

2026-12-26. A finite variable-clock factor means f(T^{r(f(n))}n)=F(f(n)), where T is the shortcut Collatz map, each r(c) is a fixed positive integer, f takes finitely many colors, and F is a deterministic transition. This is not an ordinary one-step factor. All results below are independent of synchronization estimates and of the Collatz conjecture.

## 1. Small literal counterexample

Let f(n)=A iff n≡6 mod9, and B otherwise. Put r(A)=1, r(B)=2, F(A)=F(B)=B. Then every positive integer respects the macro instruction:
* From 6 mod9 an even step goes to3 mod9; an odd step goes to a 3-unit.
* From B two even steps preserve the status of being outside6 mod9 (4 has inverse7 mod9, fixing each of the nonunit residues 0,3,6). If any odd step occurs the result is a 3-unit and can never become divisible by3 under either shortcut branch.

The coloring is periodic, hence automatic in **every integer base**, via the usual residue DFA. Its transient color has density1/9. The eventual recurrent macro boundaries from A occur at odd physical times, from B at even physical times. This is a literal realization of incompatible phase marks, no synchronized-pair assumption needed. It is a second construction distinct from the [binary valuation-state tree](https://github.com/eliottcassidy2000/each-problem/commit/a60f9647e41b18f6c3de4808aed3aba2ef2f49b9).

## 2. Full classification for colors periodic modulo 3^a

Fix an integer a≥1 and assume f(n) depends only on n mod M=3^a, with every color realized. Then every finite variable-clock factor has a **single fixed recurrent color B, and F(c)=B for every c**. Thus no cycles of length>1 and no transient path of length>1 are possible in this odd-modulus periodic class, although binary automatic (not odd-periodic) trees can be much richer.

Proof: on residues modulo M the two possible branch maps are E(x)=x/2 and O(x)=(3x+1)/2, division meaning multiplication by the inverse of2. For any initial residue x and every parity word of length t, CRT realizes that word and residue by an infinite arithmetic progression of positive seeds (the parity-word map is bijective modulo2^t). For a fixed input color c, the k macro steps take a deterministic physical time t_k(c)=sum_{i<k} r(F^i(c))≥k. Every parity word of that length from any chosen residue of color c must therefore land in color F^k(c).

The affine map O fixes −1 and its multiplier 3/2 is nilpotent mod3^a: O^a(x)=−1 for every x. After this, s even steps give −2^(-s); these residues exhaust all 3-units for 0≤s<P=2·3^(a−1), since 2 has order P modulo3^a (LTE, v3(2^(2k)−1)=1+v3(k)). For any t≥a+P−1, a word of t−a−s arbitrary initial steps, a odd steps, then s even steps realizes each desired unit endpoint at exactly time t. Applying this at t_k(c)≥a+P−1 shows every unit residue must have one common color B. Since the modulus is odd, each color class has a representative n odd. Its first step is a 3-unit; units stay units under either branch. Hence whatever its positive macro duration, its endpoint has color B: F(c)=B identically, including F(B)=B.

## 3. Complete constructive characterization and maximum transient density

Let U be the unit residues of Z/3^a, and let S be the set of nonunit residues also assigned B. Every unit must be assigned B by Section2. For a chosen coloring of the remaining residues and durations r(c), the macro condition is now equivalent to the **all-even** constraints

    E^{r(c)}(x) in U union S   for every x of color c.

Indeed whenever any odd step occurs, all subsequent residues are units, automatically B. Every all-even prefix is compatible with each odd-modulus residue by CRT, so the constraints are both necessary and sufficient, not just a sufficient recipe.

In particular S must intersect each E-orbit of nonunits, including zero. There are precisely a such orbits: one for each exact 3-valuation v=1,...,a−1 (primitive root 2 on modulus3^(a−v)), and the singleton zero. Conversely any S meeting all these orbits yields a factor: choose r(B)=P, and for each other residue choose a transient color with duration the least positive E-hitting time to S (combine residues with the same hitting time if desired). Root-only constraints hold since E^P=id; all transient durations have the required destination. All maps are automatic in every base.

Hence the root has at least 2·3^(a−1)+a residues; this is attainable by selecting one nonunit representative per orbit. The maximum total transient density is

    (3^(a−1)−a)/3^a = 1/3−a/3^a,

tending to 1/3. One can give every nonroot residue its own transient color, attaining that many transient states of positive density. For a=1 there is no possible nonconstant factor; a=2 allows exactly the mod9 example up to choosing which of 3 and6 is the extra root residue.

This is a precise cut between **periodic in all bases** and more general binary valuation-dependent automatic factors. It does not prove that there is no nontrivial recurrent cycle for all automatic variable-clock factors.

## 4. Exact modular replay

```js
const table=[];
for(let x=0;x<9;x++){
 const c=x===6?1:0,r=c?1:2;let q=[x];
 for(let t=0;t<r;t++)q=q.flatMap(v=>[5*v%9,5*(3*v+1)%9]);
 if(q.some(v=>v===6))throw Error("macro");
 table.push([x,c,r,[...new Set(q)].sort((a,b)=>a-b)])
}
console.log(table)
```

Archive lenses: the [physical inverse tree](https://github.com/eliottcassidy2000/math/commit/bec04856c5aa824936240800c9688fda5f45d531) retains literal integer height, while the present construction only uses exact congruence, arbitrary parity realizability and macro boundary times. The [all-height pair excursion](https://github.com/eliottcassidy2000/math/commit/efc4edd7f5cd04225245fb3fe9608650141f8fc2) separates clock return from actual equality. The [hierarchical CRT clocks](https://github.com/eliottcassidy2000/math/commit/1d62da1b7ab4d1355c263879d5a31ee4a9da69ee) similarly distinguish physical marks from duration totals. The [binary valuation tree](https://github.com/eliottcassidy2000/each-problem/commit/a60f9647e41b18f6c3de4808aed3aba2ef2f49b9) uses actual valuation depth to allow multi-step transients, which the proved odd-periodic classification forbids. None is an ordinary factor theorem or a convergence claim.
