# Exact three-phase scalar mark diameters through depth eight

[The three-phase universal lift](https://github.com/eliottcassidy2000/math/blob/c1d81c89475921ea6b900be9a93ad4a1066e1aa4/research/gauss-gilbreath-three-phase-universal-lift.md) separates sign preservation from absence of zeros. We can optimize its scalar marks exactly at finite depth. Universal here means all increasing odd tapes, one fixed periodic mark word and a common positive dilation that can be chosen sufficiently large, preserving a fixed odd wheel Q via D≡1 mod 2Q.

For depth R=2,3,4,5,6,7,8, the minimum diameters of period-three integer marks are **3,3,3,4,7,12,21**. The least diameters if one insists on sorted marks (0,1,M) are **3,3,3,4,7,12,24**. At depth eight the only minimum sorted sets are (0,4,21) and (0,17,21). Permuting the phases makes no difference to the *universal* criterion: cyclic phase shift is already tested, and reversing the dependency window reverses the sign of the first derivative and transposes the remaining choices. More explicitly, reversing the inputs negates first differences in reverse order, introducing a global sign in any particular stencil; the first absolute row itself reverses. The stencils tested include all lower-row signs and thus their reversals modulo an overall sign. For equal marks the arithmetic progression always produces a zero through depth three; at depth two a word with two equal marks has a bad first-row perturbation on one phase but the increasing base precludes a depth-one zero, so we instead check the depth-two case directly: a nonconstant word with two equal marks need not vanish at depth two. Consequently the diameter table above is for **three distinct marks**, as in the Rule 90 lift. With repetition allowed the depth-two optimum is instead 1, attained by (0,0,1); the depth-three and later entries are unchanged.

## Why the finite criterion is exact

Let A be the signed difference operator, (Ax)_i=x_{i+1}−x_i. Start from a two-entry top subtraction row vector (−1,1). Pull it back through rows r−1 down to 2 by multiplying its current coordinates by arbitrary signs and then applying Aᵀ. Pull it back once more through depth 1 by Aᵀ with no additional signs: the underlying tape is increasing. Normalize every row up to a global sign. At the bottom sum coefficients by the three cyclic classes; denote the grouped row (a,b,c). Test bU+cM≠0 in every physical rotation for marks (0,U,M), and repeat through r≤R. Rule 90 guarantees (a,b,c) has two odd entries, independent of freeze (the four states of the Boolean pair are the same four states as the marked four-vertex tournament XOR register). A vanishing direction therefore has a genuine rational ratio, never an undefined all-zero test.

**Sufficiency.** For a large dilation D the centered perturbation changes signed subtractions at depth r by at most Q M 2^r. Enforce D>Q M 2^R and its wheel congruence. If the perturbed actual subtraction were zero, freeze its actual sign pattern and apply its resulting row to the original scaled tape plus the marks. Its mark value is nonzero and smaller in absolute value than D, and the scaled base value is divisible by D, impossible. This does not require that at a former tie both tapes choose the same signs.

**Necessity.** Any enumerated signed pattern below a top tie has a realization with all lower comparisons strict. Set the top two absolute values equal and positive. To recover the row directly beneath, prescribe its successive differences to be the desired signs times those two positive values (or, in the first inverse step, use the two coordinates of the tied row as the prescribed magnitudes). Integrate, translating the entire recovered row by a large integer so every entry is positive. Iterate this until the positive first-difference row, then choose it even by doubling all values and integrate once more to an odd increasing tape. Each sign pattern is realized exactly. Scale its gaps by an arbitrarily large odd integer to keep the lower strict comparisons under the fixed bounded mark perturbation; the top base subtraction is still zero. So if the frozen row annihilates the marks, the perturbed tape has a zero on that cell. To choose a given rotation, prepend at most two arbitrary increasing odd sites; the marked window's causal cone is unchanged.

For the repeated-mark exception at depth two, the grouped row is a cyclic permutation of (1,−2,1), which does not vanish on (0,0,1). At depth three, any repeated-mark period gives a zero on an arithmetic progression (its depth-two row is a cyclic permutation of (0,d,d)). The all-equal case already fails at depth two.

## Replay

In the replay the numerator/denominator key is M/U in lowest terms. Global normalization keeps one sign from each pair. This exhaustive finite result is not an asymptotic diameter bound or a claim about consecutive primes.

```js
function census(R) {
  const diff = w => [-w[0], ...w.slice(1).map((x,i)=>w[i]-x), w.at(-1)];
  const gcd = (a,b) => b ? gcd(b,a%b) : a;
  const forbidden = new Set(), out=[];
  for(let r=2;r<=R;r++) {
    let state=[[-1,1]];
    for(let n=2;n<r;n++) {
      const next=new Map();
      for(const w of state) for(let k=0;k<2**(n-1);k++) {
        let v=diff(w.map((x,j)=>j && ((k>>(j-1))&1) ? -x : x));
        if(v[0]<0) v=v.map(x=>-x);
        next.set(v.join(','),v);
      }
      state=[...next.values()];
    }
    for(const row of state) {
      const c=[0,0,0]; diff(row).forEach((v,i)=>c[i%3]+=v);
      for(let k=0;k<3;k++) {
        const b=c[(k+1)%3], d=c[(k+2)%3];
        if(b*d<0) {
          const s=gcd(Math.abs(b),Math.abs(d));
          forbidden.add(Math.abs(b)/s+'/'+Math.abs(d)/s);
        }
      }
    }
    let M=1,a=[];
    while(!a.length) {
      M++;
      for(let A=1;A<M;A++) {
        const s=gcd(M,A);
        if(!forbidden.has(M/s+'/'+A/s)) a.push(A);
      }
    }
    let unit=2; while(forbidden.has(unit+'/1')) unit++;
    out.push({r, states:state.length, M, a,unit});
  }
  return out;
}

console.log(census(8));
```

Archive transfers: [the marked four-vertex line graph](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) keeps comparison directions when compressing to XOR, [guarded Fibonacci tape updates](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209) suggest backward integration for realizing a prescribed transcript, and the [signed matrix phase algebra](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) distinguishes a working residue clock from the integral cost of making it scalar.
