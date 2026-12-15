# Joint zero-pin closure in the ternary Gilbreath triangle

The [mod-three all-zero-run rule](https://github.com/eliottcassidy2000/math/blob/1983fd8853c5158a9ecc869265740b8be06f0f91/research/gilbreath_mod_three_exact_sign_relaxed_residue_language_20261215.md) extends to arbitrarily scattered zero and nonzero pins, simultaneously at arbitrary depths. This is a necessary test on actual primes and a complete test on the positive integer tapes with the same prime residue word. It does not choose the actual prime gaps.

## Exact joint test

Write G_0 for the gaps, and G_{r+1}(i)=|G_r(i+1)-G_r(i)|. The residue word of consecutive primes larger than 3 fixes the entire zero mask of G_1 modulo 3: G_1(i) is zero iff the three prime residues at i,i+1,i+2 agree. Indeed the two gap residues are equal exactly when both are zero; consecutive nonzero gaps have opposite residues. Working with half-gaps makes no difference, since 2 is invertible modulo 3.

Use every cell from G_1 onward as a vertex and every parent-parent-child triple as a rule: **two zero vertices force the third zero**. Initialize with the forced G_1 zeros and every requested zero. Repeatedly apply the rule. Reject exactly when the closure meets a forced or requested nonzero. An implementation enqueues each newly forced zero; each cell touches at most three triples. Time and space are linear in the size of the finite triangular region. A rejection certificate is a chain of local deductions (represented as a DAG, not expanded as a tree).

Necessity holds over every modulus once the first marked row is supplied: parents both zero give child zero, and child zero means its two parent residues are equal.

For ternary sufficiency label every unclosed cell nonzero. No triangle has exactly two zeros. Choose representatives of the nonzero flags in each row independently. For each two adjacent nonzero cells, choose equal representatives if the child is marked zero, and opposite representatives if it is marked nonzero. The constraints run on disjoint paths, so assign the first of each path either unit and follow the constraints. A zero/nonzero parent pair has nonzero child automatically. Two nonzero child representatives differ only up to sign, so prescribed representatives on a row describe the output of the preceding layer for suitable choices of signs. Do this starting at G_1; the fixed residues in G_0 already produce the right G_1 flags, and either sign can be chosen for each nonzero entry there. Thus all requested flags have a consistent modular sign assignment.

To realize those comparison signs in an actual finite positive integer tape, first build a positive real tape with strict signs by downward-row inversion from the bottom: each preceding row is determined by signed successive increments up to a common additive constant, which can make all its values strictly positive. Scale the top by an arbitrarily large factor and round its gaps to their required classes modulo 3. Every absolute-difference comparison is continuous and the finite list of margins scales linearly while the rounding error is bounded. Equivalently round to classes modulo a fixed wheel by CRT if desired, e.g. even gaps, divisible by every prime up to the number of sites except 3. This yields a matching tape and can ensure the resulting prime-offset pattern is admissible, but does not produce actual consecutive primes.

## A small joint obstruction and a scope test

The actual consecutive hull (47,53,59,61,67) has G_1 flags (0,*,*) modulo 3. Write the next row as (L,R) and the last cell as V. L is nonzero. The individual requests R=0 and V=0 are each feasible with the same residue word: for the former make the two right G_1 units equal, and for the latter make them opposite and choose the resulting units at L,R equal. The joint request is impossible: R=V=0 forces L=0. Conversely, one may use the closure to list all forced zeros shared by the completions, since the closed set itself is realized. Thus independently testing arbitrary pins, even on different rows, loses information.

The modulus matters. The consecutive hull (19,23,29,31) gives first-fold magnitudes 2 and 4. Modulo 5 these are in different sign classes. No choice of signs can make the next fold zero, but the two nonzero parents and one zero child pass the Horn rule. See [the row-two sign-class transition graph](https://github.com/eliottcassidy2000/math/blob/0607140df252873e74b6729cf0ec209997bfd0ff/research/gilbreath_row_two_sign_free_residue_transition_graph.md).

The closure is a joint projected test, in the sense of the [sparse Newton lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/7edab536a593e2b6b8c64eb182755d06010ce925/abstract-concepts/projected-newton-lattice-for-unequal-moment-precision.md), but the output here is Boolean closure, not a lattice over the integers. The sign graph has paths, in contrast with the [one-edge attached-clique chart](https://github.com/eliottcassidy2000/abstract-structures/blob/757c7fdda28ab8d1797ed4bd6c4886325be897bb/concepts/erdos600-catalan-shared-shores/attached-piece-mass-onset.md), where an odd cycle can force zeros and a prescribed mass adds a separate integral constraint. Finally a witness built for each specified residue word is not a [uniform gate over a family](https://github.com/eliottcassidy2000/abstract-structures/blob/597b7cb09a6b7f7bc965c66aa5df9057e3d93e5a/abstract-concepts/pointwise-primitive-covector-versus-uniform-torus-gate.md): the absolute signs on actual prime data are not chosen. In particular, the [location-dependent actual-prime run bound](https://github.com/eliottcassidy2000/math/blob/fbed1b65a566e184ef1840ac1a6ac7c3513e77ee/research/gilbreath_fixed_modulus_uniform_run_bound_via_short_prime_strings.md) pays for locating a prime string; Horn closure by itself pays no such arithmetic cost and does not improve that bound.

## Replay

This exhausts all first-row masks and all subsequent partial markings through first-row width five (1,901,460 cases), comparing closure with full local-mask enumeration. The path argument above, not this finite check, proves actual sign-relaxed realization.

```js
console.log((()=>{
let checked=0;
for(let n=2;n<=5;n++) {
 const rows=[];let v=0;for(let r=0;r<n;r++)rows.push(Array.from({length:n-r},()=>v++));
 const T=[];for(let r=1;r<n;r++)for(let i=0;i<n-r;i++)T.push([rows[r-1][i],rows[r-1][i+1],rows[r][i]]);
 const masks=[];
 for(let m=0;m<(1<<v);m++)if(T.every(t=>t.reduce((s,i)=>s+((m>>i)&1),0)!==2))masks.push(m);
 for(let a=0;a<(1<<n);a++){
  const all=masks.filter(m=>(m&((1<<n)-1))===a);
  function scan(i,z,o){
   if(i<v){scan(i+1,z,o);scan(i+1,z|(1<<i),o);scan(i+1,z,o|(1<<i));return;}
   const expect=all.some(m=>(m&z)===z&&!(m&o));let last;
   do{last=z;for(const t of T){const b=t.reduce((s,i)=>s|(1<<i),0),x=z&b;if(x&&(x&(x-1)))z|=b;}}while(z!==last);
   if(expect===Boolean(o&z))throw Error([n,a,o,z]);checked++;
  }
  scan(n,a,((1<<n)-1)^a);
 }
}
return checked;
})());
```
