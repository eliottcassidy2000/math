# Two single-flip gates can require any prescribed dilation

The [mass-two mixed-plane report](https://app.slack.com/archives/C0CR5PHT4LR/p1797072242133299) raised the question of whether the factor two in its simplest hole was a universal repair. In the following growing-dimensional **single-coordinate-flip** model, no constant dilation repairs all holes. Every integer \(q\ge2\) occurs as the least repair, and a witness fills at scale \(k>0\) exactly when \(q\mid k\).

## Model and dictionary

In a binary cube, put the even and odd words on opposite sides of a gate. The available edges change one bit, and their color is the index of that bit. A two-gate generator pairs one edge of gate A with one edge of gate B of the same color. The four endpoint margins are the demand. A filling is equivalent to two nonnegative edge tables with the required margins and equal color totals: once the totals agree, pair the edges within each color, by a transportation table (over the same coefficient domain). For signed integers this transportation step works too, now without nonnegativity.

A cube word is the row of apex-to-base arcs in an ordered, apex-marked tournament with the base tournament fixed. Even and odd label the parity of that row, and a color is the index of the reversed apex arc. Equivalently the word is a diagonal sign matrix with this parity as its determinant sign. Keep the labels. This is an exact dictionary for the one-coordinate-flip gate, not a theorem about arbitrary additional moves or forgetting labels. In the signed-permutation variant whose moves are single sign flips and signed transpositions, diagonal endpoints induce precisely the gate above: a signed transposition cannot connect two diagonal endpoints.

## Construction and exact scale test

Write \(n=q+1\), and use colors \(a_1,\dots,a_n,b_1,\dots,b_n\). Extra coordinates serve as tags. Give the \(n\) tags distinct even words of length \(1+\lceil\log_2 n\rceil\), for example binary addresses with appended parity. The cube dimension is \(2n+1+\lceil\log_2 n\rceil\).

For each \(i\), gate B has the vertices of one cycle in tag layer \(i\). Starting at the all-zero active word, flip
\[
 (a_j,b_j)_{j\ne i},\quad (a_j,b_j)_{j\ne i}
\]
in increasing \(j\), returning to the start. Every supported vertex has demand 1. This is an induced \(4q\)-cycle: any shortest cyclic segment of edge length \(s\le2q\) uses \(s\) distinct coordinates, so the Hamming distance is \(s\). Distinct even tags are separated by at least two bits, eliminating any cross-layer edge. (The repeated-coordinate description of geodesic cube cycles also appears in [Graph cycles and diagram commutativity](https://www.numdam.org/article/DIA_2012__S67-68__177_0.pdf#page=26).)

Gate A is a star. Its even center is zero; its odd leaves in colors \(a_j,b_j\) have demands \(2,2(q-1)\), respectively. Give the center the total leaf demand \(2nq\). Thus each of the four margins has mass \(2nq\). All other margins are zero.

Under dilation by \(k\), the degree equations on cycle \(i\) force its edge weights to alternate \(z_i,k-z_i\), with the \(a\) edges carrying \(z_i\). Each color in that cycle appears twice, both times on the same matching. Gate A fixes every color count, so matching positive colors gives
\[
\sum_{i\ne j} z_i=k\qquad(1\le j\le n).
\]
Subtract equations to see that every \(z_i\) is equal; then \(z_i=k/q\). The \(b_j\) counts are automatically \(2qk-2k=2(q-1)k\), exactly as required. These weights are nonnegative. They give a rational filling for \(k=1\) and an integral filling if and only if \(q\mid k\). No omitted edge can appear in a nonnegative filling, since it would touch an endpoint with zero demand. The reduced system is \(J_n-I_n\); its determinant has magnitude \(q\) and its cokernel is cyclic of order \(q\), since column differences identify all standard generators. The all-ones right-hand side above has exact order \(q\).

## Why the full signed lattice does not detect the holes

In gate B start with each cycle's all-\(b\) matching, and in gate A use its prescribed star. Both give integer edge tables with the correct margins. The color-total discrepancy (A minus B) is \(+2\) in every \(a_j\) and \(-2\) in every \(b_j\). On the full B cube, the alternating signed circulation around an \(a_j,b_j\) square shifts color totals by precisely \(2(e_{a_j}-e_{b_j})\), with zero change to every endpoint margin. Add those circulations. Entries outside the supported face are allowed in this signed argument; they are disallowed in a nonnegative filling. The resulting equal color totals can be paired by integer signed transportation, proving membership in the full generator lattice. Thus these are genuine holes, not merely failures of a parity test.

This separates two mechanisms: a signed square transports \(2\) units between arbitrary colors, but the supported nonnegative long cycles transport those units in locked groups. After halving all color differences, it is the incidence matrix \(J-I\), not parity, that controls the obstruction. The \(q=2\) control already has matching color parities on the two supported gates and still requires doubling.

Archive cues: the [Thue–Morse coordinate decomposition](https://github.com/eliottcassidy2000/math/blob/0a5d4f3e3ec25e058d9378861a035a84e05f02f8/poke-forum/post_1782337786972.md) suggested reading repeated flips as labeled parity words, while the [forced-edge tournament baseline](https://github.com/eliottcassidy2000/math/blob/ed8f1173745061964657c796ef7996211e6ba329/05-knowledge/results/anomaly_detection_s115.out) suggested making the allowed support explicit before counting. The numerical bound here grows with the dimension; it does not update the mass-two census in any fixed chart, affect Gilbreath, or construct an absolute shtuka.

## Exact replay

The replay checks all induced edges, the common color totals, and independently enumerates every alternating-weight choice for the smallest instances.

```js
// Node.js or any ES2020 engine.
function check(ok) { if (!ok) throw Error("certificate mismatch"); }
function bit(j) { return 1n << BigInt(j); }
function verify(q) {
  const n=q+1, t=Math.ceil(Math.log2(n)), cycles=[];
  const vertices=[];
  for(let i=0;i<n;i++) {
    let tag=BigInt(i), parity=0;
    for(let j=0;j<t;j++) parity^=(i>>j)&1;
    tag=(tag | (BigInt(parity)<<BigInt(t)))<<BigInt(2*n);
    const word=[];
    for(let j=0;j<n;j++) if(i!==j) word.push(j,n+j);
    const labels=word.concat(word);
    let v=tag;
    const path=[];
    for(const label of labels) { path.push(v); v^=bit(label); }
    check(v===tag && new Set(path).size===4*q);
    cycles.push({path,labels});
    path.forEach((x,j)=>vertices.push({x,i,j}));
  }
  for(let a=0;a<vertices.length;a++) for(let b=0;b<a;b++) {
    const {x,i,j}=vertices[a], w=vertices[b], d=x^w.x;
    const cubeEdge=d!==0n && (d&(d-1n))===0n;
    const distance=Math.abs(j-w.j);
    check(cubeEdge===(i===w.i && (distance===1 || distance===4*q-1)));
  }
  function verifyFilling(k,z) {
    const colors=Array(2*n).fill(0);
    for(const {labels} of cycles)
      labels.forEach((r,j)=>colors[r]+=j%2?k-z:z);
    const target=Array.from({length:2*n},(_,j)=>2*k*(j<n?1:q-1));
    return target.every((v,j)=>v===colors[j]);
  }
  check(verifyFilling(q,1));
  check(verifyFilling(2*q,2));
  for(let k=1;k<q;k++) for(let z=0;z<=k;z++) check(!verifyFilling(k,z));
  if(q<=4) {
    for(let k=1;k<=q+1;k++) {
      const counts=Array(n).fill(0);
      let found=0;
      function walk(i) {
        if(i===n) {
          const total=counts.reduce((a,b)=>a+b,0);
          if(counts.every(z=>total-z===k)) found++;
          return;
        }
        for(let z=0;z<=k;z++) { counts[i]=z; walk(i+1); }
      }
      walk(0);
      check(found===(k%q===0?1:0));
    }
  }
}
for(let q=2;q<=24;q++) verify(q);
```
