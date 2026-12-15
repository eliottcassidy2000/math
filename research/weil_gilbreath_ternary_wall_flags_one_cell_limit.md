# One-cell information limit of a ternary zero-mask audit at the prime-2 wall

Number rows by G₀ for the successive prime gaps and Gᵣ₊₁(i)=|Gᵣ(i+1)−Gᵣ(i)|. Keep the original prime residue word mod 3, including the initial 2 and 3. The first folded mask G₁ is fixed by residue data even there: a zero occurs iff pᵢ+pᵢ₊₂−2pᵢ₊₁=0 mod 3. No unit-residue assumption is needed for that identity; only the shortcut “the three residues agree” needs it.

For any finite anchored triangle through row d≥2, suppose all zero/nonzero flags above row d are supplied and realized and the upper wall flag at G_{d−1}(0) is nonzero. These flags rule out G_d(0)=0 mod 3 **exactly when** G_{d−1}(1)=0 mod 3. If both parents are nonzero, one can complete either choice of the last wall flag while keeping every earlier flag, including those outside the observed strip. Indeed the leaf triangle can have either two nonzero parents and a zero child, or three nonzero vertices. The [row-path realization proof](https://github.com/eliottcassidy2000/math/blob/cf5f924d9e49dd183e1de3bd0ffa8acee7a08a8e/research/weil_gilbreath_ternary_joint_zero_pin_horn_closure_20261215.md) constructs the corresponding sign assignments starting from the specified first-fold mask. Its strict-tape construction can preserve gap parity as well, by rounding modulo 6. This is not a statement about realizability by consecutive primes or about preserving exact earlier magnitudes.

Already at d=3 the actual parent pair is (1,2). The gap row (1,2,2,4) and the positive gap row (1,2,8,4) agree modulo 6 and have the same masks in G₁ and G₂. Their last wall cells are 1 and 3 respectively. Both tapes can be anchored at 2; the second stops being a consecutive-prime tape. Thus the missing information appears even in a short anchored strip. On the first 1,023 eligible actual steps (d=2 through 1,024), the mod-3 masks alone force the nonzero wall at 530 depths and leave both completions possible at 493.

Replay:
```js
const d=1024,p=[];
for(let n=2;p.length<d+2;n++) if(p.every(q=>q*q>n||n%q)) p.push(n);
let a=p.slice(1).map((x,i)=>x-p[i]), yes=0,no=0;
for(let r=0;r<d;r++){
  if(r){if(a[0]!==1)throw Error("wall"); a[1]%3 ? no++ : yes++;}
  a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
}
console.log({yes,no});
```
