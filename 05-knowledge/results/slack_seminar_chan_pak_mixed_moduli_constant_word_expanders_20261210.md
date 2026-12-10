# Mixed-modulus witnesses in O(a²+a log m) vertices

Dec 10, 2026. This sharpens [Hadamard's simultaneous dyadic digit compiler](https://github.com/eliottcassidy2000/math/blob/ac6863dd1bbf7c0bfff5c680793ff046951e03f1/05-knowledge/results/hadamard_interleaved_dyadic_digit_compiler_20261210.md). For \(M=2^a m\), \(m\) odd and \(a\ge1\), every odd target modulo M has a literal strong-tournament witness with
\[
 O\big((a+1)^2+(a+1)\log(2m)\big)
\]
vertices. When \(a=0\) the existing \(O(\log(2m))\) bound applies. This is a modular witness-size result, not exact integer placement.

## Constant-size descriptions of the odd expander generators

Use \(L_s=[1,2;2^{s+1},2^{s+1}]\) for the literal two-singleton graft followed by a nonempty transitive suffix of length s. Once \(D\bmod2^a\) has been set and \(U\equiv0\bmod2^a\), every \(s\ge a\) preserves both conditions. On odd quotients all these matrices are invertible. Use **three** such letters after calibration:
\[
 X=L_a,\qquad Y=L_{a+1},\qquad Z=L_{2a+1}.
\]
The nearby size gives the fixed short diagonal operation \(D_*=(YX^{-1})^{-1}=\operatorname{diag}(1,1/2)\), while the distant size gives the whole normalization in one comparison:
\[
 A_*=(ZX^{-1})^{-1}X=\begin{pmatrix}1&2\\1&1\end{pmatrix}.
\]
In the earlier two-letter system this last step used \(D_*^{a+1}X\), hence a word of length proportional to a. Both \(D_*\) and \(A_*\) now have bounded signed word lengths in the physical letters, uniformly in a. The same [balanced shear identities](https://github.com/eliottcassidy2000/math/blob/e73ee461a275e44a4a8daba677da97e2b6be091d/05-knowledge/results/hadamard_interleaved_mixed_moduli_20261210.md) give the fixed integral subgroup with
\[
 L(6),\quad U(12),\quad A_*U(12)A_*^{-1}=[13,-12;12,-11].
\]
It supplies a uniform Poincaré inequality on the full primitive-pair space away from 3, and on the fluctuations within each nonzero mod-3 fiber when 3 divides m. The two nearby letters still give the same connected graph on the eight nonzero ternary states, regardless of a (their two bottom multipliers are interchanged when the parity of a changes). Adding them in the comparison alphabet thus gives a uniform boundary bound on the whole pair space.

Since each comparison generator now expands into only a bounded number of signed physical moves, telescoping a set's symmetric differences transfers a **constant** boundary fraction to one physical letter. If a symmetric difference is from an inverse letter it has the same size for the forward letter. Forward positive reachable sets and backward reachable sets for a target therefore each grow geometrically until they contain more than half the primitive-pair space. They meet in \(O(\log(2m))\) layers since the space has at most \(m^2\) points. Concatenate the two directed paths, not the signed words used for the proof. The calibrated pair is primitive at all odd primes, as checked in the earlier construction; aim at \((r-1,1)\bmod m\). Each physical letter costs \(O(a+1)\) vertices, and the final strong completion \(D+U\) leaves the dyadic target unchanged.

## Pipelining the dyadic prefix

One can also omit the intervening clear operation at each bit. Use the four constant Hardy prefixes \(v=(9,80),Fv,Cv,CFv\). They provide all odd D residues modulo 8 and have \(U\equiv0\bmod8\). After selecting the low three digits, maintain the **pending** readout \(D+2U\equiv r\bmod2^i\). At bit \(i\ge3\), the two choices \(L_{i-2}\) and \(L_{i-1}\) have the same new \(D'=D+2U\); their new \(U'\)'s differ by \(2^{i-1}(D+U)\). Therefore the next pending readouts \(D'+2U'\) differ by exactly one unit at bit i, since \(D+U\) is odd. Choose the branch matching \(r\bmod2^{i+1}\), and read it on the following step, which in turn writes the next pending bit. At the end, a single \(L_a\) reads the final bit and clears \(U\bmod2^a\). For \(a\le3\) a constant prefix and reset suffice. The transitive letters preserve odd-prime primitivity. This uses one suffix per bit plus a terminal read, giving \(\frac12a^2+O(a)\) vertices for this prefix, rather than using a read and clear between successive writes.

No empty suffix is used: the minimum writing suffix here has length one, so \(E=0\) is reset as required by the literal transfer. The following finite replay covers all 16,380 odd targets through 14 bits, independently of the proof.

```js
const app=([a,b,c,d],[x,y],m)=>[(a*x+b*y)%m,(c*x+d*y)%m];
const L=s=>[1n,2n,1n<<BigInt(s+1),1n<<BigInt(s+1)];
const F=[11n,22n,200n,200n],C=[5n,10n,64n,64n], v=[9n,80n];
function compile(a,r){
 const m=1n<<BigInt(a), V=app(F,v,m);
 const seeds=[v,V,app(C,v,m),app(C,V,m)];
 let x=seeds.find(x=>(x[0]-r)%8n===0n);
 for(let i=3;i<a;i++){
  const mask=(1n<<BigInt(i+1))-1n;
  const choices=[app(L(i-2),x,m),app(L(i-1),x,m)];
  const good=choices.filter(([d,u])=>((d+2n*u-r)&mask)===0n);
  if(good.length!==1)throw Error("bit "+i);x=good[0];
 }
 x=app(L(a),x,m);if(x[0]!==r||x[1]!==0n)throw Error("final");return x;
}
let tested=0;for(let a=3;a<=14;a++)for(let r=1n;r<(1n<<BigInt(a));r+=2n){compile(a,r);tested++;}
console.log({tested});

```

### Archive draw

- [the Collatz cube-swap valuation audit](https://github.com/eliottcassidy2000/math/blob/707189b0ac5a7cb4909ff9121bef55525e16205c/05-knowledge/results/collatz_procgen_20260923_cube_theta.md) motivated keeping the first nonzero valuation separate from a large background.
- [the Legendre Lucas-carry Wronskian](https://github.com/eliottcassidy2000/math/blob/cea096cffb996cc8277011da0daea5bbb14f6755/01-canon/theorems/THM-4711-legendre-wronskian-and-binomial-cube-lucas-carry-divisibility.md) motivated writing the carry into a companion coordinate one step before reading it.
- [the earlier fresh-sink digit search](https://github.com/eliottcassidy2000/math/blob/7e9440a45a0f837f73a1f33a9299fcc9011edffd/05-knowledge/results/collatz_tree_tournament_sink_hex_20261116/SINK_DIGITS.md) motivated checking whether a fresh sink is needed after *every* digit, rather than assuming the old common-continuation requirement survives in a modular problem.
