# Eleven Catalan torus sheets versus eleven odd cycles: exact linear labels, exact action obstruction

2026-12-28. Read receipt: uploaded conversation, exchange 19 (zero-based blocks 36–37), normalized text offsets [561744,586350), lines 22506–23636. The actual two messages were read in full. This contribution develops the question of a natural correspondence between a prime-exponent torus kernel and the eleven cycles of a six-site apex tournament; it does not reproduce the private transcript.

## 1. Two literal eleven-element spaces

The [Catalan torus construction](../05-knowledge/results/catalan_carmichael_torus11_runner_20261129/README.md) is
\[
(x,y)\mapsto (x^2y^7,x^3y^5),\quad
\det\begin{pmatrix}2&7\\3&5\end{pmatrix}=-11.
\]
The kernel is (z²,z) for z^11=1. Fix a primitive root ζ to name these sheets by t∈F₁₁, with t↦(ζ^(2t),ζ^t). Multiplication of kernel points is addition in F₁₁.

For a transitive chain of five named vertices split into a first block of length two and a last block of length three, add an apex beating the first block and losing to the last. Every odd cycle contains the apex; its old vertices occur in their increasing chain order, so the old-vertex subset determines the cycle. The allowed masks are precisely the even-cardinality subsets meeting both blocks. In binary with the two-site block as the two least significant bits,
\[
\mathcal S=\{5,6,9,10,15,17,18,23,27,29,30\}.
\]
There are eleven; the Hamilton count is 1+2·11=23 by the odd-cycle packing identity (there cannot be two disjoint cycles here). Thus cardinality agrees, but the two carriers have very different operations.

## 2. Exact linear label classification over F₁₁

Let (a,b,c,d,e)∈F₁₁⁵ be weights on the five indicated bits and send a mask m to the sum of its selected weights. There are exactly **120** weight vectors for which this restriction is a bijection onto F₁₁. They form one orbit under multiplying all weights by any nonzero field element, permuting the two-site block, and permuting the three-site block. A representative is
\[
(a,b,c,d,e)=(1,2,5,8,0).
\]
In EVERY valid weight system, both weights in the short block and exactly two in the long block are nonzero. One long-block weight is literally discarded. This does not lose the corresponding physical bit on the even-parity domain, because it is determined by the other four bits.

For the representative, the sheet-to-mask table is
\[
\begin{array}{c|rrrrrrrrrrr}
t&0&1&2&3&4&5&6&7&8&9&10\\\hline
m&27&17&18&29&30&15&5&6&23&9&10.
\end{array}
\]
This supplies the requested actual correspondence with (ζ^(2t),ζ^t).

### A 55-set certificate of completeness

Write C=c+d+e. Eight of the sums are a+u,b+u for u∈{c,d,e,C}, and the remaining three are a+b+C−x for x∈{c,d,e}. If all eleven sums distinct, a≠b and the four u-values are all distinct. Normalize b−a=1 by nonzero scalar multiplication. Put U={a+c,a+d,a+e,a+C}, and let z=a+C be its distinguished point. The two translates U and U+1 must be disjoint, i.e. U is a four-subset of the 11-cycle with no consecutive entries. There are exactly (11/7)binom(7,4)=55 such sets, counted by their cyclic gaps≥2.

Write S=Σ_{u∈U}u. The identity defining C gives a=S/2−z. The last three output values are {S−z+1−u:u∈U\{z}}. They must be precisely F₁₁\(U∪(U+1)); comparing the sums of these three-element sets gives z=2S+9. Thus the distinguished point is forced. Only two of the 55 independently checkable sets pass:
| U | z | (a,b) | unordered (c,d,e) |
|---|---:|---|---|
| {1,3,6,9} | 3 | (1,2) | (0,5,8) |
| {1,4,7,9} | 7 | (9,10) | (0,3,6) |

These are related by exchanging the two short weights then negating all weights. The exact normalized count is 2·3!=12, and undoing the normalization gives 120. This is a finite classification, not an assertion of a canonical unique label system on the abstract tournament. It is independently reproducible by either the following 55-set check or direct 11^5 enumeration.

~~~js
const mod=x=>(x%11+11)%11;
let hits=[],checked=0;
for(let mask=0;mask<1<<11;mask++){
  let U=Array.from({length:11},(_,i)=>i).filter(i=>mask>>i&1);
  if(U.length!==4||U.some(x=>U.includes((x+1)%11)))continue;
  checked++;
  let S=U.reduce((s,x)=>s+x,0)%11,z=mod(2*S+9);
  if(!U.includes(z))continue;
  let a=mod(6*S-z),K=mod(S-z+1);
  let W=Array.from({length:11},(_,i)=>i)
    .filter(x=>!U.includes(x)&&!U.includes(mod(x-1)));
  let Z=U.filter(x=>x!==z).map(x=>mod(K-x)).sort((a,b)=>a-b);
  if(Z.join()===W.join())hits.push([U,z,a,mod(a+1),
    U.filter(x=>x!==z).map(x=>mod(x-a)).sort((a,b)=>a-b)]);
}
console.log(checked,hits); // 55, exactly the two rows
~~~

## 3. But no nonidentity affine sheet symmetry survives as an affine XOR symmetry

Now forget the redundant fifth parity bit and regard the allowed domain as a subset D of F₂⁴. Its 11 addresses are
\[
D=\{1,2,5,6,7,9,10,11,13,14,15\}.
\]
Its complement is the affine two-plane L={0,4,8,12} together with a single point p=3 outside L. L is uniquely recoverable as its only affine plane (any other plane would meet it in at least three points and hence equal it). Any affine F₂⁴ symmetry preserving D must therefore preserve L and fix p.

The affine stabilizer of this plane and point has order 192: AGL(4,2) has 322560 elements, and acts transitively on the 35·4 affine two-planes and 12 possible outside points per plane, so the stabilizer order is 322560/(140·12)=192. The torus affine-label group AGL(1,11), t↦a t+b, has order110. Their common subgroup acting compatibly on D has order dividing gcd(192,110)=2 (D spans the full four-space, so restriction is faithful). Thus a nontrivial surviving action could only be a reflection t↦b−t.

In fact NONE survives. The three addresses p+(L−L)\{p}={7,11,15} are intrinsically invariant under this stabilizer; in the representative sheet labels their set is {8,0,5}. The only reflection preserving that three-set is t↦5−t (it fixes 8). Yet the four addresses 5,9,7,11 have XOR zero, while their reflections in the sheet labels are 10,6,7,15, whose XOR is nonzero (4). Every affine map over F₂ preserves a four-point XOR-zero relation. Therefore this reflection is impossible, completing the proof. Scaling or permuting the weights takes any of the other 119 labels to the representative by an affine coordinate change and an affine sheet relabeling, so the conclusion is invariant across the full classified bank.

Thus not only the order-eleven translation, but even the inverse-sheet reflection cannot be transported as an affine XOR map of the compressed even-parity addresses under ANY valid linear label. There is an exact set bijection, and even an exact mod-eleven additive read, but **no nontrivial affine torus action descends to affine binary chart dynamics**.

## 4. Smallest faithful linear binary lift of the actual kernel action

The [old torus kernel note](../05-knowledge/results/catalan_carmichael_torus11_runner_20261129/README.md) already records the finite field splitting and the five inverse pairs. Here is its exact dynamical interpretation for this cycle-space chart. A faithful linear F₂ action of C₁₁ needs dimension at least ord₁₁(2)=10: an eigenvalue of order eleven lies in an extension whose degree is divisible by ten. This is sharp via multiplication by an element θ of order eleven in F_(2^10), using an orbit {θ^t : t∈F₁₁}. Map each selected cycle m to θ^{label(m)}. This gives a faithful binary-linear realization of the transported torus translation, at dimension ten. The inverse map on this orbit is Frobenius x↦x^(2^5), a binary-linear involution since 2^5=−1 mod11. Inverse pairs have traces θ^t+θ^(−t) in F_(2^5); this read forgets the sign. Thus the table's eleven cycles, the ten-dimensional full linear action, and five inverse-pair coordinate space are three typed levels rather than one cardinality coincidence.

The minimal affine binary dimension for a faithful translation action is also ten: an affine map of odd prime order has a fixed point (average its orbit in characteristic two, since 11=1 in F₂), and translating that fixed point reduces it to the linear case.

## 5. Secondary source/status check and bounded connections

The exchange also used Schanuel, Fibonacci switches, Moore expansions and the open Chan–Pak port realization. The [Dec 19 independent Lean verification report](https://math.mit.edu/~drew/schanuel/) indeed reports a passing classical Schanuel theorem matching the Formal Conjectures statement, with the whole closure replay passing lean4lean; the single-process native fresh whole-closure check exhausted memory, not a counterexample. Under that established formal theorem, the stated nine-number independence deduction is correct: start with 1,iπ, then append logπ and the independent prime logs (a rational relation exponentiates into an algebraic multiplicative relation of e,π or prime factors); then append π,e logπ, independent by the prior algebraic independence. Schanuel supplies the two final exponentials. These coordinates can authenticate relations, but do not themselves imply integral port realizability.

The [prime-quartet switch](../05-knowledge/results/hyperelliptic_kernel_catalan_20261129/ADDITIVE.md) supplies the underlying 8/9 additive gap and opposite product change, the [critical reciprocal ledger](../05-knowledge/results/simplex_spc_cover_ledgers_20261208/README.md) keeps the Egyptian-fraction total, and the [Catalan torus note](../05-knowledge/results/catalan_carmichael_torus11_runner_20261129/README.md) retains the multiplicative exponent placement. The new correspondence above is one concrete way to connect these in the requested framework while distinguishing the allowed set map, group action, information discarded by the parity constraint, and action-level obstruction. It is not a proof of Chan–Pak or a claim that 23 alone identifies these structures.
