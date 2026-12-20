# 48 obstinate/Riesel classes and a marked order-24 subwheel in a divergent tower

This is a finite marked comparison, not a proof of Riesel minimality, the elliptic Riemann hypothesis, or any equivalence between the problems.

## Inversion preserves every named divisor witness

Let (P=\{3,5,7,13,17,241\}), (M=\prod P=5,592,405), and (L=2M). The orders of 2 modulo these primes are ((2,4,3,12,8,24)). The [ACL2 Riesel paper](https://arxiv.org/abs/1110.4671) certifies the classical coefficient (509203); the [repo's phase audit](../05-knowledge/results/harmonic_reader_residual_20261116/WHEELS.md) gives the two covers modulo translation. For a unit (k) and (u=k^{-1}\bmod M),
\[
p\mid k2^e-1\quad\Longleftrightarrow\quad p\mid u-2^e\qquad(p\in P).
\]
This transfers the entire signed-off coverage board, not just its support size. Enumerating the 55,296 phase assignments gives 48 full covers, in two length-24 translation orbits. The corresponding CRT centers are the two doubling orbits of 2,036,812 and 2,313,487 modulo (M). Inversion permutes the union (on phases it reverses every residue). Lifting to the odd representative modulo (L) gives **48 classes simultaneously certified Riesel and obstinate by this bank**. The least positive representative in this restricted construction is 509,203, not the least obstinate number or a claim about the least Riesel number. Its inverse gives the odd class (10,280,827\pmod {11,184,810}).

A divisibility hit does not normally exclude equality with its prime. Here the explicit 48-by-24 check gives (u\not\equiv 2^e+p\pmod M) for every class, every slot and every (p\in P). Hence no difference (u-2^e) can equal its supplying prime. Positive candidates are then composite or 1. At (e=0) the difference is even and greater than 2 for every positive odd representative. On the Riesel side, every positive odd representative is at least 509,203, so each named prime is a proper divisor. Both normalized patterns have singleton-hit counts (8,4,1,1,1,1); in particular every named prime is indispensable inside either unaugmented pattern.

Replay (all arithmetic below fits exactly in JavaScript's integer range):

```js
const P=[3,5,7,13,17,241], D=[2,4,3,12,8,24], M=5592405;
const a=[], R=new Set();
function scan(i){
  if(i<6){for(let r=0;r<D[i];r++){a[i]=r;scan(i+1)}return}
  if(Array.from({length:24},(_,e)=>e).some(e=>!D.some((d,j)=>e%d===a[j]))) return;
  let u=0, s=1;
  for(let j=0;j<6;j++){
    while(u%P[j]!==2**a[j]%P[j]) u+=s;
    s*=P[j];
  }
  R.add(u);
}
scan(0);
if(R.size!==48) throw Error("cover census");
for(const u of R){
  if(![...R].some(v=>(u*v)%M===1)) throw Error("inverse");
  for(let e=0;e<24;e++) for(const p of P)
    if((u-2**e-p)%M===0) throw Error("prime equality");
}
if(Math.min(...[...R].map(u=>u%2?u:u+M))!==509203) throw Error("odd lift");
```

## Four marked affine factors persist; two witnesses do not appear by growth

The linked [Divergence.pdf](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf), Lemma 2 and the “Other starting groups” paragraph before §10, explicitly allows replacing the four odd primes in its seed. Choose (3,5,17,241). The resulting seed has order (503,439,360\) by the direct-product formula, and has the same reported center-rank progression as the paper's original seed. From stage 1 the four permanent factors are (\operatorname{AGL}_1(p)). The marked element (x\mapsto2x) in each has orders (2,4,8,24), so the simultaneous mark has order 24. Conjugation carries those elements into the next copy of the centerless affine factor (see the discussion after (18)); the growing variable factor does not change the four marks.

In the (509203) wheel these four factors witness **22 of 24** positions; the missing residues are 11 and 19, supplied by 7 and 13, respectively. No four of the six named clocks can do better: each omitted clock owns at least one different singleton-hit residue. This is a marked periodic subsystem in the paper's divergent tower, not an arithmetic proof furnished by the tower. In particular the archive's [tagged carry/transport model](automorphism-tower-tagged-carry-exact-transporter.md) is a comparison of marked transition data, not an identification of canonical towers.

## Elliptic symmetric powers: exactly which local sign went missing?

The [elliptic RH manuscript, Introduction and §1.1](https://github.com/openai/math/blob/main/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/build/main.tex#L174-L270) describes local Frobenius traces and a comparison of global height and local intersection estimates. Our [marked Paley Euler-factor dictionary](cauchy-bsd-paley-marked-triples-local-euler-factor.md) supplies a local trace in its split-cubic setting; it supplies no global cancellation estimate. The following test specifies what a proposed coarser observer must retain.

At a good prime (p), let (a=\alpha+\beta) and (\alpha\beta=p). Twisting by an unramified quadratic character with value (-1) replaces both eigenvalues by their negatives. **Even symmetric powers are completely blind to this sign**, including their full local Euler factors. The symmetric-square trace is (a^2-p), so recovers (|a|). The symmetric-cube trace is (a(a^2-2p)); for odd prime (p) its coefficient (a^2-2p) cannot vanish for integral (a). Thus degrees (2,3\) recover the original signed Euler factor at every odd good prime. At (p=2,a^2=4), the symmetric fifth trace (a(a^2-p)(a^2-3p)=-p^2a) repairs the lost sign, an exact (3\to5) exception. This supplies a local data check, not an audit of the manuscript's asserted height inequality or off-critical-line exclusion.

Across the three settings the safe transfer is: keep a labeled witness through the comparison. Inversion preserves named Riesel divisors; the tower preserves four named scalar marks without furnishing the other two; even symmetric powers erase a sign that odd powers can recover. None of these finite statements purchases a global height or minimality argument.
