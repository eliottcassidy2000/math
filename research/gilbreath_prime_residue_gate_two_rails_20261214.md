# A prime-side parity gate: two rails, isolated defects, and a wheel barrier

**Scope:** exact for genuine consecutive primes where stated. Arbitrary mixed prime-residue words below are conditional on Dickson. Neither result asserts a uniform cap on magnitudes or proves Gilbreath's leading-edge conjecture.

[Ramanujan's sparse odd-input question](https://app.slack.com/archives/C0CR5PHT4LR/p1797223146093869) asks for a prime-side alternative to assuming a few odd inputs. The [maximum-symbol ancestry](https://github.com/eliottcassidy2000/abstract-structures/commit/90ad63ed54a83c21fe30e900de4178decedf39a8) gate is exact; [the iid zero-run clock](https://github.com/eliottcassidy2000/math/commit/b41e23e5f524e286ca9b9f4b5fcbec93c56c6ec8) and [finite rank](https://github.com/eliottcassidy2000/math/commit/0edeb1306bc652f105364fe98d02837c830e51c9) price a different, stochastic question.

## Exact parity gate and count in the prime triangle

Use odd primes p_i in actual consecutive order, x_i=(p_(i+1)-p_i)/2, and e_i=(p_i-1)/2 mod 2. Put D(x)_i=|x_i-x_(i+1)| and write T for the forward shift. Since x mod 2=(1+T)e and D mod 2=1+T, at depth d the odd-input vector is exactly (1+T)^(d+1)e. In particular at d=2^r−1 it is the two-rail read e_i XOR e_(i+2^r), by Frobenius in characteristic two. The weight in a W-cell marked interval is **the number of disagreements of the two registered mod-4 prime words**, no measure, signs, or gap magnitudes required.

At arbitrary d put m=d+1 and L=the least power of two at least m. An all-even W-cell row is equivalent to its underlying W+m residue bits being the restriction of a unique infinite solution of (1+T)^m e=0. In fact the first m bits determine a unique extension, by the unit leading coefficient; (1+T)^L=(1+T)^(L−m)(1+T)^m=1+T^L then makes it L-periodic. For m=L the constraint is just L-periodicity; otherwise the first period has only m free bits. This is finite-window exact even when W<L. When a row is also certified to lie in [0,2], this test handles the all-even gate for its later height-two read; the divided Pascal XOR remains a separate necessary bit. The [oriented-carry atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/de76d358f082e50f9944efd825d5af4d83a177a8/abstract-concepts/gilbreath-oriented-carry-as-forced-pascal.md) supplies the second-bit read when only raw residues plus comparisons are recorded.

## What real primes already force at every fixed depth

[Shiu's theorem](https://academic.oup.com/jlms/article-abstract/61/2/359/870705) gives arbitrarily long constant mod-4 runs of consecutive primes, in both classes and arbitrarily far out. Therefore for any d≥0 and W≥1, the parity row at depth d contains actual words 0^W and 0^(W−1)1 arbitrarily far out. For the latter, choose an actual constant run of at least W+d primes and stop at its first opposite residue, which exists by the infinitely many primes in the other class. In the underlying word all bits but the last agree. The earlier row cells therefore have parity 0; the last includes the unique changed bit with coefficient 1. Taking a constant run at its other end produces 10^(W−1) as well. In a triangle cut on that same edge, every row has exactly one odd cell, on the registered edge. In particular **no fixed-depth tail has only finitely many odd inputs**. This does not bound their density or promise a magnitude cap. An orange-free interval cannot be inferred from missing interior marks alone; a genuinely prime singleton can sit exactly at the unobserved edge.

There is one stricter raw-strip result: if original half-gaps in an entire window lie in [0,H] and all are 0 mod H, then they are all H, since true gaps are positive. If l is the smallest odd prime not dividing H and the window is above l, it has at most l−2 gaps; l successive points of the progression of step 2H would hit zero mod l. At cap two this excludes even two successive gate-open raw gaps. The rule does not apply to deeper rows where zero can occur.

## Why an odd wheel cannot enforce sparsity

Fix any m+W residue bits e_j and any finite odd-prime wheel. Let B be an odd squarefree integer divisible by those wheel primes and the odd primes up to W+m. Prescribe rising candidate offsets u_j=4Bj+2Be_j and origins X≡1 mod 4B. The raw gaps are 2B, 4B or 6B. Every candidate is a fixed unit at each odd wheel prime, yet it has the prescribed class modulo 4. Small primes dividing 4B are harmless, and every other prime exceeds the number of offsets, which proves admissibility.

To enforce consecutive candidates, for each unused odd offset v between the first and last u_j take a different auxiliary prime q_v larger than the span and all divisors of 4B, and require X≡−v mod q_v. None of the marked offsets agrees with v modulo q_v, since both lie in the span. CRT fixes X on a progression. Its marked linear forms are still admissible: each prime dividing the progression modulus sees only units and every other prime exceeds the number of forms. All intervening terms are now provably composite for sufficiently large X, and **Dickson**, not CRT, would make the marked terms simultaneously prime. The unit leading coefficient gives a preimage for every prescribed W-bit row under (1+T)^m, so conditional on Dickson, at a fixed depth W odd entries are possible as well as none. This full-weight example does not assert cap-two magnitudes. A proof restricted to genuine capped cones can still use that extra restriction.

## Three archive transfers

- [Convex area clocks](https://github.com/eliottcassidy2000/math/commit/4f36d59cdc44b9261648dfd3c2e3315ee5a35303): fixing one rational separation threshold means commuting with its specific rotation, not just preserving total area. Here the exact rotation is the shift by L and the screen measures its failures, rather than only the overall proportions of prime endings.
- [Heegner 7 residue chart](https://github.com/eliottcassidy2000/math/commit/c42f14f379eef85a28a30b89f17155387429c78d): conjugation exchanges the two marked doubling cosets. As an operation-level analogy, exchanging both mod-4 rails leaves a mismatch invariant, but forgetting registration destroys it.
- [Projective groups of the Platonic families](https://github.com/eliottcassidy2000/math/commit/7abf395692b24a8fda0b9c4d099982bb894d3d91): its marked action on the five Klein four subgroups identifies A5 independently of another permutation realization. Here keep the named shift and the endpoints rather than collapsing them into an unlabeled bit histogram. The same archive also gives the exact Fermat-product reading of Lucas's binary rows; neither geometric analogy implies a new prime theorem.

Replay (Node.js): run the JavaScript below. It checks 81,924 Lucas/two-rail rows, 8,166 finite periodic extensions on all-even rows, 1,536 isolated-front parity checks and 2,044 finite wheel words. It does not use prime samples to prove any infinite assertion.

```js
"use strict";
const assert = (b,m) => {if(!b)throw Error(m)};
const fold=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const pow2ceil=m=>{let p=1;while(p<m)p*=2;return p};
let masks=0,periods=0,fronts=0,wheels=0;
for(let len=2;len<=12;len++) for(let w=0;w<2**len;w++){
 const e=Array.from({length:len},(_,i)=>w>>i&1);
 const p=e.map((b,i)=>4*(i*i+1)+1+2*b);
 let row=p.slice(1).map((v,i)=>(v-p[i])/2);
 for(let d=0;row.length;d++,row=fold(row)){
  const m=d+1,L=pow2ceil(m);
  assert(row.every((v,i)=>{
   let x=0;for(let j=0;j<=m;j++)if((j&m)===j)x^=e[i+j];
   return (v&1)===x;
  }),"Lucas");
  if(L===m) assert(row.every((v,i)=>(v&1)===(e[i]^e[i+L])),"two rails");
  if(row.every(v=>!(v&1))){
   assert(e.slice(L).every((v,i)=>v===e[i]),"finite periodic extension");periods++;
  }
  masks++;
 }
}
for(let m=1;m<=24;m++)for(let w=1;w<=32;w++)for(let k=0;k<=1;k++){
 const len=m+w,e=Array(len).fill(k);e[len-1]^=1;
 let row=e.slice(1).map((v,i)=>2+i%3*2+(v^e[i])); 
 for(let d=0;d<m-1;d++)row=fold(row);
 assert(row.every((v,i)=>(v&1)===Number(i===w-1)),"isolated entering defect");
 fronts++;
}
for(let len=2;len<=10;len++)for(let state=0;state<2**len;state++){
 const W=105,offset=Array.from({length:len},(_,i)=>4*W*i+2*W*(state>>i&1));
 // X=1 (mod 4W); for m<=10, remaining primes are all >m.
 assert(offset.every((x,i)=>((1+x)&3)===1+2*(state>>i&1)&&(!i||x>offset[i-1])),"wheel");
 for(const p of [2,3,5,7,11,13,17,19]) {
   if((4*W)%p===0)assert(offset.every(x=>(1+x)%p!==0),"fixed local");
   else assert(new Set(offset.map(x=>(1+x)%p)).size<p,"large prime");
 }
 wheels++;
}
console.log({masks,periods,fronts,wheels});
```
