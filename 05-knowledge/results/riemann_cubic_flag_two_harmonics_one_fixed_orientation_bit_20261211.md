# Two pair harmonics and one fixed orientation bit recover a cubic flag

2026-12-11. The [Pollock reflection pair](https://github.com/eliottcassidy2000/math/commit/058ae5374affc525c7db8b39c1eb1dc77ccf39ae) and [one adaptive triple query](https://github.com/eliottcassidy2000/math/commit/40a2a0bf675bc33f417972269f555dcc598e671f) suggest replacing the entire labelled pair table and the adaptive point query by fixed Fourier reads.

**Theorem.** Let S be any three-element set in Z/mZ with m≥3, including composite and even m. For the faithful first character z_x=exp(2πix/m), put F_j=Σ_(x∈S) z_x^j and define

    A=|F_1|²,  B=|F_2|²,
    W=F_1³ / ∏_(x∈S) z_x.

The two pair harmonics A and B determine S up to translation and reflection. Appending the single fixed bit 1[Im W>0] determines S up to translation. That bit is necessary whenever its dihedral orbit consists of two distinct translation orbits. The orientation read is one aggregate cubic statistic, not one chosen coordinate of the triple-overlap table.

## Reconstruction by a cubic on the unit circle

Multiply the three z_x by the same unit complex number so that the product becomes one. Its choice is immaterial up to a cube root of unity. Denote the normalized sum by s. The second elementary symmetric coefficient is s̄, because the product is one and the individual conjugates are inverses. Thus the normalized points are the roots of

    Z³−s Z²+s̄ Z−1.

Also the second normalized power sum is s²−2s̄. Taking squared moduli gives B=A²+4A−4 Re(s³), and s³=W. Since |W|²=A³, the pair A,B determines W up to conjugation. Knowing the sign of its imaginary part supplies the missing choice, with no bit needed on the real locus. Solving the displayed polynomial recovers the normalized triple up to a cube-root rotation, which disappears in the translation class. More precisely, if two lattice triples have the same W, normalize and rotate by a cube root to make the two sums agree. The two root sets then agree, so the original sets differ by a common rotation. A rotation relating sets in the mth roots of unity belongs to that same cyclic group, as seen by comparing any one matched pair.

Reflection acts by W↦W̄. Hence W is real if and only if the triple is invariant under some reflection up to translation. This includes the case s=0, where the normalized polynomial is Z³−1. In real-frequency terms the orientation statistic can be computed without any adaptive query:

    Im W = Σ_(x∈S) sin(2π(3x−ΣS)/m).

Indeed, expanding the cube gives these three diagonal terms and real pair-ratio terms (the latter occur with their conjugates). For the two mod-13 Pollock flags {0,5,7} and {0,5,11} the two signs are opposite, and the values are approximately ±0.522416.

Already at m=8 the first pair harmonic alone can merge unrelated dihedral classes: {0,4,6} and {0,4,5} both have A=1, but B=1 and 5 respectively. The former is reflection-symmetric and the latter is chiral, so this A-value has at least three translation classes; no one-bit supplement to A can separate all of them. At prime modulus the exact value A alone encodes the full difference histogram, because its difference between two flags is an integral polynomial at a primitive root and the total multiplicities agree. An arbitrary modulus does not have that prime-polynomial shortcut.

## Algebraic contrast with a finite-field centered moment

At a prime p>3, subtract the centroid in F_p. Newton identities give ∑r_i³=3∏r_i for the centered roots. It changes sign under reflection and is zero just when one of the entries is the center, i.e. the flag is reflection-symmetric. The analogous modular statistic can fail even when 3 is invertible at composite modulus. The centered flag {15,21,34} mod 35 has product zero mod 35, but no centered entry is zero mod 35; it is chiral. The midpoint belonged to different slots mod 5 and mod 7. More generally for a squarefree modulus coprime to 6, zero product means every prime factor has a zero slot; at a nonconstant local projection the zero slot is unique. The modular statistic misses chirality precisely when these nontrivial local midpoint slots disagree. The faithful complex read retains their joint alignment instead of reducing each separately.

This is a trace-and-determinant encoding on a marked three-slot carrier. It neither identifies it with a crystalline Frobenius representation nor substitutes an unmarked tournament class for the orientation bit.

## Finite replay

For m=3 through 57 the script tests 9,766 translation classes; the algebraic argument, not floating-point equality, proves the theorem.

```js
let checks=0;
for(let m=3;m<=57;m++){
  const keyed=new Map(), seen=new Set();
  const mod=x=>(x%m+m)%m;
  const canonical=(a,b)=>[0,a,b].map(t=>[0,a,b].map(x=>mod(x-t)).sort((x,y)=>x-y).join(",")).sort()[0];
  for(let a=1;a<m;a++)for(let b=a+1;b<m;b++){
   const rep=canonical(a,b);if(seen.has(rep))continue;seen.add(rep);
   const ab=[0,a,b], theta=2*Math.PI/m;
   const read=j=>ab.reduce(([x,y],t)=>[x+Math.cos(j*theta*t),y+Math.sin(j*theta*t)],[0,0]);
   const sq=([x,y])=>x*x+y*y, A=sq(read(1)), B=sq(read(2));
   const imag=ab.reduce((s,t)=>s+Math.sin(theta*(3*t-a-b)),0);
   const sign=Math.abs(imag)<1e-10?0:Math.sign(imag);
   if((sign===0)!==(rep===canonical(mod(-a),mod(-b))))throw Error("chirality");
   const key=[A.toFixed(8),B.toFixed(8),sign].map(x=>x==="-0.00000000"?"0.00000000":x).join("|");
   if(keyed.has(key)&&keyed.get(key)!==rep)throw Error("alias");
   keyed.set(key,rep);checks++;
  }
}
console.log({checks});
```
