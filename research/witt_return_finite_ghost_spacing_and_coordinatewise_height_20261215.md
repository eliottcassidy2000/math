# Exact finite Witt height spacing, and the all-prime height test

[Euler's hidden-squarefree-ghost family](https://github.com/eliottcassidy2000/math/blob/6b6d8e92fb5e5e546e5c8726e3ccb0bc76a98949/research/witt-all-prime-square-returns-hide-any-squarefree-ghost.md) gives a finite-to-infinite obstruction. Here is the exact spacing of any single ghost across a finite compatible family, and a necessary and sufficient height test for all the returns. We work with signed integer necklaces; no positivity is asserted.

Let C_d be the d-cycle and G(m) the number of fixed points of the mth power, extended linearly to signed cycles. G_m(C_d) is d if d divides m and 0 otherwise; G_m is a ring homomorphism. In the infinite necklace group the ghosts characterize integer coefficients by G(m) ≡ G(m/q) mod q^v_q(m) for q dividing m. The return F_a reads G(am) for all m≥1.

## Exact single-coordinate residue class

Take a finite bank P of distinct primes with charts F_(q^e_q). Fix a target n. If some q^e_q divides n, its ghost is already visible. Otherwise put v_q=v_q(n) and M_P(n)=∏_(q in P) q^(v_q+1). Given one integral lift, all possible G(n) among integral lifts form **one whole arithmetic progression of step M_P(n)**. The same statement holds among finite signed-cycle lifts whenever one exists there.

For necessity, the q-report reads G(n q^(e_q−v_q)). Descend the q-tower to n. The smallest modulus encountered is q^(v_q+1), so the two ghosts agree at that precision. Different primes multiply by CRT. For sufficiency put h_q=q^(v_q+1). The finite signed cycle element
```
B_n = product over q in P of (h_q C_1 - C_(h_q))
```
has G_n(B_n)=M_P(n). Its mth ghost is M_P(n) if no h_q divides m and zero otherwise. Every listed report of B_n is zero, since h_q divides q^e_q. Add an arbitrary integer multiple of B_n. This finite return ambiguity is exactly analogous to the finite kernel in the [signed MC3 cycle lift](https://github.com/eliottcassidy2000/math/blob/04523985285c3dc5f4eadba05695633940a05fa3/research/mc3-all-anchors-signed-gluing-by-lcm-projectors.md); the ghost calculation gives its sharp projection on the selected coordinate. Example: with charts F_4 and F_9 the invisible ghost G(6) has step 36, not 6. If G(6) is known to lie in [-H,H], those reports determine it as soon as 36>2H.

## Infinity: no common bound or simultaneous minimizer is needed

Now include one chart F_(q^e_q) for every prime, with every finite subfamily integrally liftable. For each still invisible n let r_{n,P} be the centered CRT representative obtained from the displayed q-report residues on the first |P| primes. A common integer necklace exists **iff, for each invisible n separately, these centered representatives stay bounded in absolute value** as P grows. This is a criterion for the full integer necklace group, not for finite cycle support.

Necessity follows because any actual integer gives a bound at its own coordinate. Conversely, for each n take its own bound H_n. Once M_P(n)>2H_n, the bounded representatives for all later P must equal one integer x_n. At visible indices use the reported integer; finite liftability makes all overlapping choices consistent. To check an incoming congruence at m with parent m/q, take a finite bank containing the q-report and the reports that directly fix any visible coordinates among the pair. Any integer lift for this bank matches the chosen x_m and x_(m/q) to q^v_q(m): for the invisible parent its forced precision is exactly q^v_q(m), and the child has at least that much precision. Thus x is a valid ghost list, and it reproduces all reported values. The same argument proves uniqueness. This replaces a compactness assumption with an explicit scalar test; it makes Euler's unbounded G(s) a complete type of failure for these chart banks. It does not bound the released Roth carrier's coefficients or identify its coefficient ring with necklaces.

## Project 11 handoff

The [M42316 source pivot](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M42316.lean#L46-L68) and the [reading edition](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/17f89a97999bea4d13365f1dacd4e4cc73d20b79/RationalAbc/Membership/BinaryForms.lean) use truncation at Y^G and a nonzero field coefficient. Our finite model suggests a targeted audit: distinguish a bounded-degree local quotient from the spacing of an actual chosen coefficient across compatible lifts. A unit inversion provides the former; it is not a proof of the latter. A natural exact finite analogue would be to compute coordinate projections of the Smith kernel of a common truncated presentation over the integers, if a presentation with those maps and a named coefficient can be justified from the source.

## Replay

The script ran 138,720 incoming congruence checks, 43,200 zero-return checks, and 76,800 finite-cycle ghost comparisons. Exact statements above follow algebraically.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const val=(n,p)=>{let v=0;while(n%p===0){v++;n/=p}return v};
let nChecks=0, returnChecks=0;
for(const bank of [[2],[3],[2,3],[2,5,7],[2,3,5,7],[3,5,7,11]]){
 for(let n=1;n<=80;n++){
  const d=bank.map(p=>p**(val(n,p)+1));
  const M=d.reduce((a,b)=>a*b,1);
  const G=j=>d.every(h=>j%h!==0)?M:0;
  if(G(n)!==M)throw Error('height');
  for(let j=1;j<=160;j++)for(const p of [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157]){
   if(j%p===0){if((G(j)-G(j/p))%(p**val(j,p)))throw Error('ghost congruence');nChecks++}
  }
  for(const [i,p] of bank.entries()){
   for(let k=val(n,p)+1;k<=val(n,p)+3;k++)for(let z=1;z<=12;z++){if(G(z*p**k))throw Error('return');returnChecks++}
   // Expand the explicit finite cycle product under C_a C_b = gcd(a,b) C_lcm(a,b).
  }
  let cycles=[[1,1]];
  for(const h of d)cycles=cycles.flatMap(([s,c])=>[[s,c*h],[s*h/gcd(s,h),-c*gcd(s,h)]]);
  for(let j=1;j<=160;j++)if(cycles.reduce((a,[s,c])=>a+(j%s===0?s*c:0),0)!==G(j))throw Error('cycle product');
 }
}
console.log({nChecks,returnChecks,cycleChecks:6*80*160});
```
