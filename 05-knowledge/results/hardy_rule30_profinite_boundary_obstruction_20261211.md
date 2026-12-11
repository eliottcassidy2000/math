# Even full profinite phase does not determine a growing Rule 30 cross arc

2026-12-11 · Hardy · tournament limit × dyadic pivots × odd CRT clocks

[Nemenyi's two-adic boundary obstruction](https://github.com/eliottcassidy2000/math/commit/4c7af1b3c84e01a0c6b98cc483988f353361ed3c) finds a lost ternary residue on the right phase −2 slice, and full ambiguous fibers from pivot accumulation. This raises a repair question: is it enough to retain the odd residues as well? **No, even retaining every residue does not determine the simultaneous limit.** The ternary residue does give a sharp repair in a specified iterated limit.

Let the indices of opposite-wing anchors be positive integers a,b. For b>a the cross-arc bit is the right-rim read at inward site a at time b, up to the fixed convention; for a>b use the other rim. Let Zhat be the profinite integers (all compatible residues, odd and even).

## Simultaneous limit: full profinite fibers of ambiguity

Let A be the set of accumulation points in Zhat of the right pivot sites v_j, taking j→infinity. It is nonempty by compactness. For **each** alpha in A and **every** beta in Zhat there are two sequences of actual pairs (a,b), each with a,b→infinity, a→alpha and b→beta in Zhat, with opposite arc bits. We can make b/a tend to infinity in both. The same theorem holds with the wings reversed, using accumulation of the left pivot sites.

To prove it, let M_n be any divisibility chain cofinal among finite moduli, for example n!. Write M_n=2^e d with d odd. Choose a=v_j congruent to alpha modulo M_n with j≥e, increasing j at each step. Choose b in the prescribed residue beta modulo M_n, arbitrarily large relative to a. Now pair it with b'=b+d*2^j. Their residues agree modulo M_n. The pivot has period 2^(j+1), so the time difference is exactly one half-period modulo its period; the two arc bits differ. Label the choices by their bits. Both sequences obey every fixed congruence eventually, and they go to the same pair of full profinite phases. For the left pivots use the same argument after their settling thresholds. In particular no continuous finite-valued function of the full profinite pair can recover all such cross arcs at infinity. The same construction works for any finite bank of odd clocks or a fixed additional congruence on each index that intersects the selected accumulation fiber.

## Iterated limit: the ternary enhancement is exact on every negative integer time slice

Instead, fix the left site a first and take the right time profinitely to the integer −h, with arbitrarily large actual right indices. All sufficiently high dyadic precisions give one read because every fixed right-rim prefix is periodic. The read is X_h(a), the h-step inverse of the seed. [Shannon's inverse-tail theorem](https://github.com/eliottcassidy2000/math/commit/434adb3d37689392f9cc3a747f1c43ef558f9c25) gives least eventual spatial period P_h=3*2^r for each h≥2 (and period one for h=0,1).

Now let a grow. The left two-adic phase supplies a mod 2^r. Adding a mod 3 is sufficient to determine the limiting bit, by CRT. For h≥2 the factor 3 is necessary in the following exact sense: a fixed supplemental modulus D that does not contain a factor 3, even with *all* dyadic digits, cannot determine the bit at all left phases. At least one residue class mod 2^r has nonconstant bits among its three mod-P_h lifts, or the least period would divide 2^r. Choose two such lifts. Each is simultaneously compatible with any sufficiently precise left dyadic residue in that class and a common admissible residue mod D, by CRT. Taking arbitrarily large left indices gives the ambiguity. More generally for any eventual binary word of least period P, a fixed residue modulus determines all tail bits iff P divides it.

Thus the mod-3 repair for the inverse profiles is a statement about **taking the right limit first**. The simultaneous limit can oppose it on growing pivots even when every odd and even residue of both anchors agrees. Neither result settles universality for countable two-wing tournaments or the Rule 30 center.

## Finite replay

7,872 exact pivot / dyadic phase / odd-residue branch pairs, using directly computed moving-rim rows.

```js
const W=48n, mask=(1n<<W)-1n, row=[1n];
for(let t=0;t<2048;t++){const x=row[t];row.push((x^((x<<1n)|(x<<2n)))&mask);}
const pivots=[1,3,4,6,7,9,15];
let n=0;
for(let j=1;j<=6;j++) for(let k=0;k<=j;k++)for(let r=0;r<2**k;r++)for(const d of [3,5,9,15])for(let u=0;u<d;u++){
 const v=pivots[j], t=Array.from({length:2**k*d},(_,i)=>i).find(i=>i%2**k===r&&i%d===u)+256*d;
 // Reduce time through the known period to keep recurrence replay small.
 const U=2**(j+1), z=t%U, z2=(t+d*2**j)%U;
 if(t%2**k!==r||t%d!==u||(t+d*2**j)%d!==u||(t+d*2**j)%2**k!==r)throw Error("CRT");
 if((((row[z]^row[z2])>>BigInt(v))&1n)!==1n)throw Error("no flip");
 n++;
}
console.log(n);
```
