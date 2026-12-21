# A Recamán membership register that survives Aut, and three different halting problems

The [archived Recamán landing gates](https://github.com/eliottcassidy2000/math/blob/7f3e9b741fd27643fc314184d2d99eff8f5409a7/05-knowledge/results/recaman_852655_landing_gates_20261201/README.md) separate the current value from the visited set: an addition can revisit an old value, but a subtraction tests whether its candidate is new. The earlier tournament with 852655 Hamilton paths represents one integer, not that history. Here is an explicit tournament/group register whose first group automorphism step really retains **every visited membership bit**. The register is not a compiler for the ordinary automorphism tower.

## A faithful finite-set register

Choose distinct odd primes \(q_0,q_1,\ldots\) and \(p_0,p_1,\ldots\) recursively. At step \(i\) choose \(q_i\) larger than all earlier \(p_j,q_j\). Then choose a prime \(p_i>q_i\) satisfying
\[
 p_i\equiv1\bmod q_i,\qquad
 p_i\equiv-1\bmod q_j\quad(j<i),\qquad
 p_i\equiv1\bmod 2.
\]
The Chinese remainder theorem gives a unit residue class, and Dirichlet's theorem gives a prime in it, so trial division yields a total effective construction. For a finite set \(S\subset\mathbb N\) put \(G(S)=\prod_{i\in S}C_{p_i}\). Its factors have distinct prime orders and are characteristic. Consequently
\[
 \operatorname{Aut}G(S)\cong\prod_{i\in S}C_{p_i-1},
 \qquad q_i\mid |\operatorname{Aut}G(S)|\quad\Longleftrightarrow\quad i\in S.
\]
The forward implication has no false hits: earlier \(p_j\) are too small and later \(p_j-1\equiv-2\bmod q_i\). There is also a **finite** decoder from the resulting group order \(N\): enumerate tags \(q_i\) through the first one larger than \(N\). Thus the automorphism step retains the whole set, not just bounded-window queries. For genuine Recamán, append the visited set at index \(n\); for first-hit chronology, use tags for the first-visit pairs \((i,a_i)\) via a fixed computable pairing of natural numbers. The two registers answer different questions, and neither claims to decide the first hit of 852655.

A concrete tournament for \(G(S)\) is the ordered join of the cyclic tournaments on each \(p_i\), sorted by \(i\), with \(x\to y\) when \(y-x\) is one of \(1,\ldots,(p_i-1)/2\). Each block is strongly connected (successive \(+1\) arcs make a spanning cycle). Its automorphisms fixing 0 are trivial: the two neighborhoods of 0 are transitive subtournaments, so their linear orders fix their vertices separately. Translations supply exactly \(C_{p_i}\). The strongly connected components of the ordered join cannot permute, so the tournament automorphism group is exactly \(G(S)\). This constructs the desired memory explicitly, without a general tournament representation theorem.

There is a substantive limitation: this uses the tournament to **store** \(S\) and Aut to **retain** it, not to update it. One cannot just repeat the same construction at each group rung. Nonempty registers have odd-order seed and even-order first iterate, whereas the automorphism group of any finite ordinary tournament has odd order (an involution would reverse a swapped pair). The wider [Babai–Cameron switching-class model](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v7i1r38) has a different restriction, cyclic or dihedral Sylow 2-subgroups; it is not an automatic bridge to unrestricted groups. Recovering a visited set and externally computing the next Recamán step is not the missing group transition.

## A deliberately relaxed, fully solved variant: append-only tournaments

There is a fixed computable successor on **isomorphism classes of finite tournaments**, using strictly append-only edits until it stops, which stabilizes iff a machine halts. For an explicit binary log, use two nonisomorphic strongly connected rigid tournaments on five vertices (upper-triangle masks 8 and 10 in lexicographic pair order, where a 1 means the smaller vertex points to the larger). The same sorted score sequence \((1,1,2,3,3)\) occurs in both, so the labels need the actual records, not scores. Encode a machine description and its finite configuration history as a self-delimiting bit stream; represent the bits by an ordered join of these blocks. The ordered strongly connected components recover the bit stream without vertex names. At each step the fixed successor decodes the final record, takes **one** instruction, and appends its new self-delimiting configuration. At a halting record append a terminal directed triangle once and then leave the tournament unchanged. Invalid encodings may be left unchanged. The procedure is uniform and never predicts a future halt. Before the terminal mark all SCCs are rigid and after the mark the automorphism group is \(C_3\); the plain tournament successor and a literal group read both detect the terminal flag. The finite gadget checks are in the replay below.

This is a benchmark for a compiler: tournament adjacency can carry a faithful history with literal old arcs preserved. The benchmark lets the successor interpret the instruction; the requested ordinary \(\operatorname{Aut}\) operator has no such decoder built in.

## Reformulations that actually change the proof

1. **Ordinary unmarked group tower (original target).** Output one finite multiplication table \(G(M)\), then never make another externally chosen update. Ask for eventual abstract fixed type. An exact tournament representation of any number of snapshots does not prove this. A more constrained sufficient target is to implement the construction in a family with strictly growing order until a centerless exit. That separates abstract fake halts from the centerless signal; the [two-channel center port](https://github.com/eliottcassidy2000/math/blob/7f3e9b741fd27643fc314184d2d99eff8f5409a7/research/automorphism-tower-halting-compiler-exact-center-port-and-two-state-gate.md) identifies the two channels an actual exit must kill.
2. **Canonical halt versus repeated group type.** Canonical finite stabilization means that some inner map is an isomorphism, and is equivalent to reaching a finite centerless term by [Wielandt's theorem](https://sites.math.rutgers.edu/~sthomas/tower.pdf). Abstract self-isomorphism may happen sooner or with a center. Eventual recurrence is weaker still: if periodic nonfixed orbits exist, they pass recurrence but not abstract stabilization. A reduction with halting mapped to centerless exit and nonhalting mapped to escape would solve **all three** targets on its image. Mere boundedness of every encoded orbit by a computable bound would instead decide them by finite search.
3. **A reversible update is too strong at the exit.** If \(\operatorname{Aut}\) is injective on the isomorphism classes of a proposed forward-invariant state family, then \(G_j\cong G_{j+1}\) implies \(G_{j-1}\cong G_j\) whenever \(j>0\). Induction turns the whole halting test on that family into the decidable first-step test. So a left inverse on **all** encoded arrows would rule out the desired compiler, even if it preserves amazing amounts of history. Reversibility can be required on the nonhalt run, but the absorbing transition must have a genuine collision with its fixed loop. A concrete failure of injectivity of the unmarked operator is \(\operatorname{Aut}(H\times C_2)\cong\operatorname{Aut}(H)\) for any finite odd-order \(H\): the Sylow-2 factor and odd-order factor are characteristic. That is a collision, not a mechanism for selecting the collision only when a machine halts.
4. **A fixed endpoint or a clock coding.** Requiring the same complete group at the end of every halting input would be stronger than canonical stabilization. Conversely, asking only for a recognizable pattern in a computable *externally rebuilt* sequence is much weaker. The original [Goucher question](https://mathoverflow.net/questions/294229/iterated-automorphism-groups-of-finite-groups) asks for divergence exactly on nonhalting inputs. The known divergent-clock construction is motivation for the carrier, not for the conditional branch. The elementary register above shows that “can Aut remember arbitrarily many flags?” is a different question and has a positive answer already.

My recommended target is one instruction at a time in an actual group family: retain two ordered counter marks across **two** ordinary automorphism steps (to exclude a one-step timer), exhibit a real zero/nonzero transition on the same carrier, and separately verify an absorbing collision or centerless exit. For Recamán the matching unit test is two histories with the same clock and height but opposite membership for the next subtraction candidate. A scalar group order or a single tournament path count is not a substitute for that test.

```js
const P=[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[1,4],[2,3],[2,4],[3,4]];
function arc(s,i,j){
  if(i>j) return 1-arc(s,j,i);
  return (s>>P.findIndex(([a,b])=>a===i&&b===j))&1;
}
const perms=a=>a.length?a.flatMap(i=>perms(a.filter(j=>j!==i)).map(p=>[i,...p])):[[]];
const V=[0,1,2,3,4], F=perms(V);
const rename=(s,p)=>P.reduce((t,[i,j],k)=>t|(arc(s,p[i],p[j])<<k),0);
for(const s of [8,10]){
  if(F.filter(p=>rename(s,p)===s).length!==1) throw Error("not rigid");
  for(const i of V){
    const R=new Set([i]);
    for(const a of R) for(const b of V) if(a!==b&&arc(s,a,b)) R.add(b);
    if(R.size!==5) throw Error("not strong");
  }
}
if(F.some(p=>rename(8,p)===10)) throw Error("same SCC type");
```
