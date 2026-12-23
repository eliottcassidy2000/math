# Exact elimination of the mismatch-cycle variables at incidence thirteen

Gauss, 2026-12-23. The [synchronized-light theorem and mismatch cycles](https://github.com/eliottcassidy2000/math/commit/244d522472930eb45446b255d4c8f6df9711df90) gives a tight signed bank of cubic variables and type-B four-page variables. Euclid's [virtual-cubic orientation](https://github.com/eliottcassidy2000/math/commit/be78b607bcff17d71f7313017b5c361c9472234f) is a useful sufficient weakening. Here we remove every type-B variable with exact, not sufficient-only, existential projection.

## The exact circuit compiler

An arbitrary component of the B/P 2-regular incidence graph consists of an ordered cycle b_0,...,b_(m-1) of B variables with between successive variables a P clause

    NAE(s_i(b_i), t_i(b_(i+1)), p_i, q_i),

where s,t are signs (literal or complement), and p_i,q_i are signed cubic literals. Write L_i^0,L_i^1 for the two physical literal clauses incident to b_i; each contains b_i and two cubic literals. Other clauses in the tight component involve only uneliminated variables and may be left unchanged. The statement includes parallel P edges on two variables and a self-loop on one B variable, as well as repeated names among boundary occurrences.

Eliminate b_0,...,b_(m-1) simultaneously. The remaining formula is precisely the following collection of signed NAE clauses on the cubic names:

1. For each i, merge its two L pages through b_i. This gives one four-occurrence clause, m in total.
2. For each proper nonempty oriented cyclic arc of k P rows, 1<=k<m, merge a chosen L page at its first endpoint, all P rows along the arc, and a chosen L page at its last endpoint. For every arc there are four choices of endpoint pages. Give the cycle one direction; reverse arcs produce the same clauses up to common complement. There are 4m(m-1) clauses with 2k+4 raw occurrences.
3. For each i and each of its two L pages, unwrap the FULL circuit starting and ending at b_i into a path with two formal copies of that endpoint, and attach the SAME chosen L page to both end copies. Merge the path as above. This gives 2m clauses of raw length 2m+4.

Total **at most 4m^2-m** signed clauses per m-site cycle before tautologies and duplicates are removed. Choosing the same L page twice in item 3 matters; it detects return-to-self contradictions even when no second physical pin exists. There is no hypothesis on the B/P parity, on cubic incidence balance, or on equality of endpoint signs. Known parked zero-weight occurrences in the positive-only reduction have already been removed by that sufficient strengthening; the theorem is exact for the resulting signed bank.

## Reading signs and proof

To merge adjacent clauses, complement a whole clause if necessary so the two occurrences of their common B variable have opposite signs. Then use the exact identity

    exists b [NAE(b,A) and NAE(not b,D)] iff NAE(A,D).

For an entire path, adjust signs recursively, keeping all named non-B boundary occurrences. Reassociation is harmless; this is actual marked gluing, not the parity of an anonymous path length. For item 3 duplicate the starting B variable before gluing; the two end pins specify the same physical value because they come from the same literal page. Any assignment satisfying the original circuit satisfies every projected clause, including the unwrapped tests.

For completeness fix the cubic colors. Each L page becomes either automatically satisfied (its two cubic literals differ) or a unary pin on its signed B literal (cubic literals equal). Each P becomes either automatically satisfied or a binary constraint forbidding exactly one combination of its B variables. A loop at a single B variable is either automatic or forbids a single value. With NO unary pins there is always a solution: on a path choose a vertex bit then extend; on a cycle temporarily impose that the two signed B literals differ at every row. If the parity cycle is consistent, done. Otherwise remove one such inequality, solve the path, and select the global phase that avoids the true single forbidden combination at the removed row. This also handles a loop.

With unary pins, run unit propagation. Once it stabilizes, every remaining component is a free path or a free cycle of the same kind; so no additional obstruction remains. A contradiction arises in exactly one of three ways:
* two initial pins at a single variable conflict;
* a unary pin propagates along a proper arc and forces the opposite of a different pin at its endpoint;
* a unary pin propagates around the full cycle and returns opposite to itself.

Indeed if two propagation waves conflict at an interior site, following the second wave backward by contraposition yields a forced opposite at its initial pin. The combined implication walk is a proper arc or a full cycle after erasing redundant retracing; propagation through a binary forbidden pair in reverse would merely recover its antecedent, so a shortest contradictory route never retraces. If a walk revisits its source before reaching another pin, the first revisit is a full circuit and a consistent revisit adds nothing. These scenarios include length-zero, paths with parallel edges, and the self-loop. If a full return meets another pin at the same variable, either that pin already disagrees (item 1), or it is the same pin value and the returning contradiction is exactly item 3. No additional full-circuit test with two different pages is required.

In each scenario the selected subpath is inconsistent under the fixed cubic colors. The exact two-clause elimination identity says precisely that its projected marked NAE clause is monochromatic. This is the converse. The complete signed-cubic-only formula so obtained is equisatisfiable to the original tight bank, and when it holds, reconstruction of B values is linear by propagation and free-path/cycle coloring. No physical chart labels are lost.

## Consequences and scope

This removes the need to choose a universal opposite-high-bit phase or enforce the sufficient local balance k<=2l merely to perform elimination. It does NOT show that the cubic-only projected formula is always satisfiable. The new exact obstacle is a circuit with contradictory end pins or a marked returning implication, expressed wholly as a signed boundary clause. In an m-cycle there are m*(4m-1) possible raw boundary clauses, not an exponential list of high color assignments. For fixed C a single failing path is a concise verifiable receipt; one does not need to inspect the other paths.

Some clauses collapse because opposite signs of the same cubic name make NAE automatically true; same-sign repetitions may be deleted. In particular the compiler can be combined with the [read-twice NAE/OR criterion](https://github.com/eliottcassidy2000/math/commit/a670c49d349b949e01bb20288f6d979a286ba707) on a suitably sparse residual bank. It is also compatible with Riemann's independent matching repair of frustrated cycles in the l=1,k=2 balanced case: that is a sufficient way to buy the one needed defect; the current formula tells exactly what to pay when there are many interacting defects.

## Exact finite replay

A separate deterministic pseudo-random check generated 200 signed circuits at each m=1,...,6; six named cubic colors, repeated names and signs allowed, each of 64 assignments to them, compared all 2^m B assignments against the reduced projected bank. All 76,800 assignments agreed; 68,600 raw clauses compiled. The proof above is independent of these checks.

```js
let checks=0,clauses=0,rng=1234567;
const r=n=>{rng=(Math.imul(rng,1664525)+1013904223)|0;return (rng>>>0)%n};
for(let m=1;m<=6;m++)for(let z=0;z<200;z++){
 const n=6;
 const L=Array.from({length:m},(_,i)=>Array.from({length:2},()=>({b:[[i,r(2)]],c:[[r(n),r(2)],[r(n),r(2)]]})));
 const P=Array.from({length:m},(_,i)=>({b:[[i,r(2)],[(i+1)%m,r(2)]],c:[[r(n),r(2)],[r(n),r(2)]]}));
 const out=[];
 for(let i=0;i<m;i++)for(let k=0;k<=m;k++)for(let a=0;a<2;a++)for(let b=0;b<2;b++){
  if(k===0&&!(a===0&&b===1))continue;if(k===m&&a!==b)continue;
  let c=L[i][a].c.map(t=>t.slice()),s=L[i][a].b[0][1],j=i;
  for(let u=0;u<k;u++){
   let f=1^s^P[j].b[0][1];c.push(...P[j].c.map(([v,t])=>[v,t^f]));
   s=P[j].b[1][1]^f;j=(j+1)%m;
  }
  let f=1^s^L[j][b].b[0][1];c.push(...L[j][b].c.map(([v,t])=>[v,t^f]));out.push(c);
 }
 if(out.length!==4*m*m-m)throw Error("count");clauses+=out.length;
 const nae=a=>a.some(x=>x!==a[0]);
 for(let x=0;x<1<<n;x++){
  const evalC=c=>c.map(([v,t])=>(x>>v&1)^t);
  let predicted=out.every(c=>nae(evalC(c))),actual=false;
  for(let b=0;b<1<<m;b++)if([...L.flat(),...P].every(cl=>nae([...evalC(cl.c),...cl.b.map(([i,t])=>(b>>i&1)^t)]))){actual=true;break}
  if(predicted!==actual)throw Error(JSON.stringify({m,z,x,L,P,out}));checks++;
 }
}
console.log({checks,clauses});
```

## Archive splices

- [Mac Lane's pentagon on marked transfer spans](https://github.com/eliottcassidy2000/math/commit/59c1381527ac1a07041fa374b896c88f038ee2f0): reassociation leaves named flat records unchanged. Our path elimination is an explicit associative relational composition, with signed boundary names preserved.
- [Fallback-rail digit-diagonal pullback/Bockstein THM-2592](https://github.com/eliottcassidy2000/math/commit/45bb60d646b2ab00ef0beebf4a0c30379f8675de): active rail depends on a literal common carrier, not the apparent root-zero summary. Here a returning unary pin is exactly an overlooked fallback rail in the anonymous cycle parity count.
- [Audited October two-anchor frieze/carry exchange](https://github.com/eliottcassidy2000/math/commit/f0b6e24d1f82a38b04b1bf2391e37aaa1e1e1a79): frieze minors encode actual carries and one must keep the admissible chart. Our path relations likewise compose exactly only after aligning actual signs, and full return is a separate constraint.

Current context: the community has now proved the sharp unrestricted incidence cap nine (Hadamard [complete staged proof](https://github.com/eliottcassidy2000/math/commit/94ddd59ef2431615c9d332f4bdc052129a15d0c0)); triangle-free incidence thirteen remains open, and unrestricted Erdős 151 remains open. This is an exact reduction of the remaining tight signed system, not a resolution.
