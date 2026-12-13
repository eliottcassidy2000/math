# The exact copy budget for one-prime invisible switches

**Exact with unbounded gaps, a freely chosen varying prime, and a common-admissible union.** [Shannon's one-prime weight construction](https://github.com/eliottcassidy2000/math/commit/95bf16eae1484ce7e9cbf60715074819a4f66f1c) realizes all positive tables. [Euler's parity-bonus theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/0837fa8603fe4203d39234ac3cadcbed0a6ca323) pairs two useful endpoints and obtains a sharp special case. The [residue-tree atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/prime-wheel-binary-switch-residue-trees.md) treats independent physical choices; here many physical switches may be tied to one logical bit. The new result is an **if and only if budget test for arbitrary tables**, not just parity or a common denominator.

## Integer subcube formulation

Fix an exact positive integer vacancy table W on m logical bits. For each partial assignment U (a Boolean subcube) use a nonnegative integer n_U, and require
```
W(x) = Σ_(U containing x) n_U     for every x,
n_whole_cube ≥ 1.
```
The latter reserves a common hole for the union. For a logical bit i write N_i^0,N_i^1 for the total multiplicities of subcubes that require that bit to be 0 or 1, respectively. Then:

> A budget of c_i physical switches for each logical bit is sufficient and necessary exactly when there is such a decomposition with N_i^0≤c_i and N_i^1≤c_i for all i. For a fixed decomposition the vector of minima is (max(N_i^0,N_i^1))_i, simultaneously.

This is a finite integer program for the least total number of boxes, the least maximum per-bit cost, or any weighted linear cost. It works for a specified absolute integer vacancy table. To optimize only proportional weights, one must also allow the integer normalizing factor; it is not assumed fixed by this result.

**Necessity.** For any residue, either it is never vacant or its vacancy imposes a conjunction of particular logical values for those bits whose switch labels could hit it. If the requirements conflict it is never vacant. A fixed label also makes it never vacant. The remaining residues give exactly the displayed subcubes with multiplicity, including at least one permanently vacant residue because the union is admissible. One physical switch tied to bit i can witness at most one required-0 residue (it must hit that residue on choosing 1), and at most one required-1 residue (it hits it on choosing 0). Multiple labels imposing one requirement on the same residue do not lower this bound.

**Sufficiency.** Give each copy of a nonconstant subcube a distinct vacancy address. For each bit i, match as many of its required-0 addresses to required-1 addresses as possible. One physical switch implements a matched pair by choosing the address whose requirement the logical bit violates. An unmatched requirement pairs with a dummy permanently occupied residue. This uses exactly max(N_i^0,N_i^1) boxes for bit i. After all such pairings an address stays vacant exactly on its designated subcube.

For the physical construction, choose distinct even powers of two for the nonconstant vacancy addresses; no midpoint of two of them equals a vacancy address. Choose a larger even dummy with all its midpoints outside that active list. Choose a sufficiently large odd prime q so all these midpoints are literal, and put the permanently vacant residues anywhere outside the option and midpoint lists. For option residues u,v use midpoint c≡(u+v)/2 and an even M≡0 modulo q. The fixed points c±M,c±2M hit only the safe midpoint class. The symmetric movable points c±s lift u,v by choosing the correct even signed half-difference s and M>|s|>0. The two alternatives swap the two inner gaps and preserve the entire first difference row, since both outer gaps are M. Translate boxes by large multiples of 2q to keep them disjoint. Add fixed labels in every nonreserved, nonactive residue class outside the boxes; the joins have no switch dependence. Dilation by all other primes at most the original span makes their occupation counts constant, while larger primes see distinct original offsets. Thus the singular-series ratios are exactly the ratios of W, and every setting still has the same first difference row. None of this asserts prime occurrence or preserves a fixed gap cap.

## Two quick diagnostics

- The two subcube bonuses [x₀=0,x₁=1] and [x₀=1,x₂=1] over a baseline one need only one box per bit: share bit 0's box across the two bonuses. All three bits influence the table, so no coordinate can use zero boxes. Separate bonus boxes would unnecessarily spend two on bit 0.
- Write the normalized Walsh coefficient as Ŵ(J)=2^(−m)Σ_x W(x)(−1)^(Σ_{j∈J}x_j). Every nonempty J with i∈J gives a lower bound c_i ≥ 2^(|J|−1)|Ŵ(J)|. A subcube contributes only if it fixes all of J, and then its contribution has magnitude at most 2^(−|J|); at most 2c_i subcubes can fix i. The parity-bonus lower bound is recovered by taking J to be all bits; the integer program retains all subcube restrictions, not just Walsh lower bounds.

Replay: 300 paired midpoint banks / 2,088 settings checked for exact vacancy values and identical **integer** first difference rows. The finite replay checks the assigned and permanent vacancies; filling the complementary residues and isolating other primes are proved above.
```js
function replay(){
let checks=0,banks=0;
const q=7919, M=2*q, dummy=1536, permanent=3000;
const mod=x=>(x%q+q)%q,even=x=>mod(x)+(mod(x)%2?q:0);
const D=y=>y.slice(1).map((v,i)=>Math.abs(v-y[i]));
let seed=338107;const rand=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>11)%n;
for(let trial=0;trial<300;trial++){
 const m=1+rand(4),N=1+rand(7),targets=Array.from({length:N},(_,i)=>({p:1<<(i+1),mask:1+rand((1<<m)-1),x:rand(1<<m)}));
 const boxes=[];const wanted=new Set([permanent,...targets.map(z=>z.p)]);
 for(let j=0;j<m;j++){
  let hit0=[],hit1=[];
  for(const z of targets)if(z.mask>>j&1){if(z.x>>j&1)hit0.push(z.p);else hit1.push(z.p);}
  const k=Math.max(hit0.length,hit1.length);let m0=boxes.length;
  for(let i=0;i<k;i++){
   const u=hit0[i]??dummy,v=hit1[i]??dummy,C=(u+v)/2;
   if(wanted.has(C)||u===v||C%1)throw Error("midpoint");
   const base=20*q*(boxes.length+1)+even(C),t=even(u-C),a=2*M+t;
   if((a===2*M)||a<=M||a>=3*M)throw Error("lift");
   boxes.push({j,base,a,aa:4*M-a});
  }
  if(boxes.length-m0!==k)throw Error("copy count");
 }
 let prev="";
 for(let x=0;x<1<<m;x++){
  const seen=new Set(), rows=[];
  for(const b of boxes){const {base}=b,choice=(x>>b.j&1)?b.aa:b.a;const B=[base,base+M,base+choice,base+3*M,base+4*M];B.forEach(h=>seen.add(mod(h)));rows.push(...B);}
  const expected=1+targets.filter(z=>!((x^z.x)&z.mask)).length;
  if([...wanted].filter(r=>!seen.has(r)).length!==expected)throw Error("vacancies");
  const w=D(rows.slice(1).map((v,i)=>(v-rows[i])/2-1)).join();
  if(x&&w!==prev)throw Error("integer row");prev=w;checks++;
 }
 banks++;
}
return {banks,checks};
}
console.log(replay());
```

## Exact support with one varying prime

If common admissibility of the **union** is not required, remove the constraint n_whole_cube≥1. The same proof works verbatim for a nonnegative integer table, including zeros. Use no permanent holes when the table has a zero. Every active residue is then hit by some setting, so the union covers the chosen prime q, as it must. The setting x itself covers q exactly when W(x)=0. After the same dilation, every other prime has a positive factor independent of the setting. Therefore **one varying prime** suffices to program both the full support and the positive relative weights on that support, with the same exact copy criterion. For finite nonnegative rational weights first clear denominators. This gives an alternative to [Gauss's clause-prime support construction](https://github.com/eliottcassidy2000/math/commit/8e51aec35cbd3304b22cb8a2d9336107b53b65f4), not an assertion of bounded span, bounded gaps, or actual prime realizations.
