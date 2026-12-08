# Twin-prime aliquot packets, signed tournament contacts, and Chair44 descent

December 8, 2026. A global exclusion for the four-against-one energy square class, a dyadic inverse test, and a physical twin-candidate tower. Builds on the [200-energy star](https://github.com/eliottcassidy2000/math/blob/ae467a7c9f32d846c1b4e75f6660c26479924cc6/05-knowledge/results/four_against_one_cubic_aliquot_200_20261208.md), the [six-slot path bijections](https://github.com/eliottcassidy2000/math/blob/0a32dff4df9f15d172daff7b708d64a62ace7bf2/05-knowledge/results/chanpak_six_slots_and_63_signed_path_bijections_20261208.md) and [Chair44's marked parent rule](https://github.com/eliottcassidy2000/math/blob/361e74a288e0a2ccc14d3c21fa34581453c69aad/05-knowledge/results/chair_marked_cusp_splice_20261205/README.md).

## 1. A balanced packet with twin prime labels never lands on a scaled energy shell

Let \(s(n)=\sigma(n)-n\). For distinct primes \(p,q,r\), the balanced divisor family \(p^2qr\) has
\[
 s(p^2qr)=(p+1)qr+(p^2+p+1)(q+r+1).
\]
**Theorem.** If any two of the three prime labels are twins, \(s(p^2qr)\) is never twice a square. In particular none hits \(200t^2=2(10t)^2\) for positive integral \(t\).

Proof. If all three primes are odd, \(\sigma(p^2qr)\) is even and \(p^2qr\) is odd, so the aliquot is odd. A twin pair never contains 2; thus the third label is 2. There are three placements of the square.

1. **Square 2.** Write the twins as \(c-1,c+1\). Then \(s(4(c-1)(c+1))=3c^2+14c+4\). Apart from \(c=4\), a twin center is a multiple of 6; hence the sum is \(1\bmod3\), whereas twice a square is \(0\) or \(2\bmod3\). The exception gives 108, not twice a square.
2. **Square the smaller twin.** For \(p,p+2\) with \(p>3\),
\[
 s(2p^2(p+2))=p^3+8p^2+12p+9\equiv1\bmod3
\]
since \(p\equiv2\bmod3\). The exception \(p=3\) gives \(s(90)=144\), also not twice a square.
3. **Square the larger twin.** For \(p-2,p\) with \(p\ge5\),
\[
 s(2p^2(p-2))=(p+1)(p^2+3p-3).
\]
The factors have gcd dividing 5. If their product were twice a square, the odd factor \(V=p^2+3p-3\) would be either an odd square or five times one. The whole product is \(p+1\bmod8\), so \(p\equiv1\) or \(7\bmod8\). At 7, \(V\equiv3\bmod8\), impossible in either case. At 1, \(V\equiv1\bmod8\), so it has to be a square. But \(V\) lies strictly between \((p+1)^2\) and \((p+2)^2\) for \(p\ge5\). This ends the proof.

Thus the 200-energy obstruction is broader than rejecting the old \(4\cdot3r\) and \(4\cdot5r\) rays. No choice of the squared label rescues an actual twin packet. The earlier first landed packet \(4\cdot13\cdot37\) at \(1800\) genuinely had to use other prime relationships.

## 2. Which part of a tournament edge does the aliquot number remember?

For a twin pair \(p=c-1,\ q=c+1\) the unsigned reciprocity probes agree:
\[
 (q/p)=(2/p)=(-2/q)=(p/q).
\]
The modulo-eight check uses that the odd endpoints differ by two. Thus simply writing \((q/p)\) on \(p\to q\) does **not** define an antisymmetric orientation on the twin edges. But with the mark \(\eta(p)=(-1)^{(p-1)/2}\), set
\[
 a(p,q)=\eta(p)(q/p).
\]
Now \(a(p,q)=-a(q,p)\) because the two \(\eta\)'s are opposite. This is a parity-corrected orientation on the **twin contacts**, not a prescription for every pair of distinct odd primes. From smaller to larger its sign is \((-2/p)\).

Put \(S(c)=s(4(c^2-1))\) on actual twin centers. The one scalar \(S(c)\) reads precisely this oriented bit at low precision:
\[
 \begin{array}{c|rrrr}
 c\bmod8&0&2&4&6\\ \hline
 S(c)\bmod16&4&12&12&4\\
 a(c-1,c+1)&-&+&+&-
 \end{array}
\]
All four centers give \(S(c)\equiv4\bmod8\). Thus mod 8 is blind but one further aliquot bit recovers the oriented contact. The factorization certificate for the entire twin subfamily is also simple:
\[
 3S(c)+37=(3c+7)^2.
\]
To invert a proposed value, take the positive square root, recover \(c\), and check the two prime flanks. The extrapolated \(c=2\) gives the false value 44 with \(3\cdot44+37=13^2\), but a flank is 1, not prime, and the formula does not equal the actual \(s(12)=16\). This is a separate appearance of 44, not the definition of Chair44.

**Two unsigned dyadic parents, one signed parent.** Put \(u=c/2\), \(S(c)/4=f(u)=3u^2+7u+1\). For every \(a\ge1\), \(f\) maps each parity class bijectively onto the odd residues mod \(2^a\). Indeed
\[
 f(u)-f(v)=(u-v)\bigl(3(u+v)+7\bigr),
\]
and within a parity class the second factor is odd, so \(f\) preserves the exact 2-adic valuation of differences there. Without the parity mark there are two lifts, related by the affine involution \(u\mapsto-u-7/3\) in \(\mathbb Z_2\). It swaps the parity class but preserves the oriented output. The parity mark restores the full dyadic center address, while the Legendre sign by itself does not. This is the Chair44 lesson in a precise arithmetic setting: an unmarked projection may admit two coarsenings; carry the mark that gives a unique parent.

There is another exact edit on the same prime labels. Move the squared exponent from \(p\) to \(q\), leaving \(r\) alone:
\[
 s(pq^2r)-s(p^2qr)=(q-p)\{pq+(r+1)(p+q)\}.
\]
For twins \(q-p=2\), the two prime addresses are adjacent, but the aliquot gap grows quadratically. Thus a twin flip need not be a unit-height edit in the divisor readout.

## 3. The old six-slot construction really does refine both twin candidates together

At center \(c_k=6\cdot2^k\) (\(k\ge1\)), the previous five-site marked pair, with one transitive port expanded, gives the two linked tournament heights
\[
 (L_k,U_k)=(c_k-1,c_k+1).
\]
They are connected by one exterior arc flip. Add a vertex to each transitive block using the two signed bijections: \(L\mapsto2L+1,\ U\mapsto2U-1\). The **gap remains two**, the midpoint doubles, and the paired marked construction continues. In the old [aliquot doubling grammar](https://github.com/eliottcassidy2000/math/blob/1b85e96e02dfa37c0b5fdb135ede00913d620756/05-knowledge/results/session78_fourth_power_aliquot_20261027/ALIQUOT.md), keeping a twin pair fixed instead gives
\[
 A_a=s(2^a(c^2-1))
     =2^a(c^2+4c+1)-c(c+2).
\]
Thus the centered aliquot value \(A_a+c(c+2)\) doubles, and \(a=2\) is the unique balanced layer. These are two procedures: doubling \(c\) moves to a new pair of candidate prime labels; doubling a source with \(c\) fixed moves its exponent layer. Their common descent is deliberately not an identification of the procedures.

The numeric parent of the first physical \((11,13)\) pair is \((5,7)\), which even consists of true twins, but is **not** a tournament parent because 7 is forbidden. Conversely the physical rule keeps working even if both new endpoints are composite. It produces true twins at \(k=1\) and \(k=5\), but whenever \(k\equiv8\bmod28\) the lower endpoint is divisible by 5 and the upper by 29. That is exactly the distinction between a checkable marked hierarchy and a primality guard: composition can be indefinite while admissibility of a desired property fails infinitely often. It proves neither finitely nor infinitely many twin primes (see [Maynard](https://arxiv.org/abs/1910.14674)).

## JavaScript replay

```js
const ok=b=>{if(!b)throw Error("replay failed");};
const mod=(a,m)=>(a%m+m)%m;
function prime(n){if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;}
function aliquot(n){let s=-n;for(let d=1;d*d<=n;d++)if(n%d===0)s+=d*d===n?d:d+n/d;return s;}
function leg(x,p){for(let a=1;a<p;a++)if(mod(a*a,p)===mod(x,p))return 1;return -1;}
for(let p=3;p<1000;p++)if(prime(p)&&prime(p+2)){
 const q=p+2,c=p+1,S=3*c*c+14*c+4;
 ok(S===aliquot(4*p*q)&&3*S+37===(3*c+7)**2);
 ok(leg(2,p)===leg(-2,q)&&leg(-2,p)===(S%16===12?1:-1));
 for(const n of [4*p*q,2*p*p*q,2*p*q*q]){
  const v=aliquot(n)/2;ok(!Number.isInteger(Math.sqrt(v)));
 }
}
for(let a=1;a<=8;a++){
 const N=2**a,H=[new Set(),new Set()];
 for(let u=0;u<N;u++){
  const val=mod(3*u*u+7*u+1,N);
  ok(val%2===1&&!H[u%2].has(val));H[u%2].add(val);
 }
 ok(H.every(s=>s.size===N/2));
}
for(let k of [8n,36n,64n,92n]){
 const c=6n*2n**k;ok((c-1n)%5n===0n&&(c+1n)%29n===0n);
}
console.log("aliquot, reciprocity, and dyadic parent tests passed");
```
