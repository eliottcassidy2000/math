# Exactly twice the cyclotomic minimum: 7-splits, 3-by-5 triangles, and two cells

The [first two orbit shells](cyclotomic_orbit_gram_integral_smith_first_two_shells_20261210.md) and [Euler's full band below twice the minimum](https://app.slack.com/archives/C0CR5PHT4LR/p1796867308974699) leave the equality boundary \(E=2\varphi(d)\) to classify. It has exactly three disjoint types. Within one CRT cell there are two genuine geometries: a \(4+3\) split at prime 7 and an equilateral triple distributed as \(2+2+1\) on the 5-axis, which is possible only when a 3-axis supplies the equilateral triple. The third type consists of two separate occupied cells.

Write \(P=\prod_{p\mid d,\ p\ {\rm odd}}p\), \(R=d/\operatorname{rad}(d)\), and count integral ledger classes modulo the saturated kernel. Then exactly
\[
 \boxed{\quad
   RP\bigl(10\,{\bf1}_{7\mid d}+12\,{\bf1}_{15\mid d}\bigr)
       +\binom R2(2P)^2
 \quad}
\]
classes have energy \(2\varphi(d)\). In particular, the shell can be absent altogether (e.g. \(d=5\)), can be populated in two different ways inside a single cell (e.g. \(d=105\)), or can occur from repeated prime digits even with no within-cell geometry.

## Exhaust the equality in one cell

Take the CRT factors in increasing prime order. The rank-one 2 direction does not affect normalized norms, and without later odd primes the rank-one or hexagonal lattice (3 direction) has no level at twice its minimum. At each new \(p\ge5\), slice into \(p\) vectors of the previous lattice and let \(b\) denote its minimum. The new energy is \(\sum_{i<j}\|v_i-v_j\|^2\) with minimum \((p-1)b\). On the \(2(p-1)b\) shell:

* **One outlier:** this just propagates a previous double-minimum vector; there are \(p\) choices for the outlier's position.
* **Two distinct values with both groups of size at least two:** sizes \(2,p-2\) would require ratio \((p-1)/(p-2)\) for the squared norm of their difference. This is strictly between 1 and \(3/2\), hence impossible by the previous shell bound. For smaller group at least three, the pair count is at least \(3(p-3)\). This is at most \(2(p-1)\) only at \(p=7\), where equality requires sizes \(3,4\) and a minimal difference. (There is no such size split for \(p=5\).)
* **Three or more values, sizes \(p-2,1,1\):** subtract the majority slice. Both outliers must be previous minimizers: one nonminimal would cost at least \( (p-2)(1+3/2)b+b >2(p-1)b\). Their difference would have to have squared norm \(2b\), equivalently the two minimal vectors would have to be orthogonal. They cannot be orthogonal in one cell: each is a signed tensor monomial, and every local factor of their inner product is either \(q-1\) or \(-1\) before scalar normalization.
* **All other distributions with at least three values:** the largest group has size at most \(p-3\). The least possible number of unequal pairs is \(3p-7\), attained in the maximal concentration \(p-3,2,1\). This exceeds the budget except at \(p=5\), giving \(2,2,1\) and exactly eight unequal pairs. All three values must then have pairwise minimal differences. Before the 5 direction there is only the rank-one lattice or the 3-axis hexagonal lattice. The former does not have a minimal triangle, the latter does, for instance \(0,e_1,-e_2\) modulo constants.

These are exhaustive: if more than one CRT cell is nonzero at the total energy \(2\varphi(d)\), exactly two must each have minimum energy. Otherwise the unique occupied cell is of one of the two types just proved, with one-outlier lifts along all later primes.

## Multiplicities and how to tell the tied geometries apart

A cell has \(2P\) first-shell classes, because its first shell is the signed monomials with an arbitrary coordinate on each odd axis (the 2-axis contributes only global sign). The 7 split chooses the minority three positions in \(\binom73=35\) ways; multiply by the number of previous minimizers and by one position per later axis. The result is \(10P\) per cell. At the 5-axis choose the singleton in 5 ways and partition the other four sites into two unordered pairs in 3 ways; order these two pairs deterministically, and translate the singleton to zero. The first minimal vector has 6 choices on the 3-axis and its minimal-distance partner has 2 (the two unit-hexagon neighbors). This gives \(5\cdot3\cdot12=180\) times the later-axis choices, or \(12P\) per cell. Finally choose two distinct cells and a minimizer independently in each to obtain the final term.

The shell value alone does not distinguish the types. The cell-occupancy count first separates the two-cell type. In one occupied cell, the largest new split distinguishes the \(4+3\) mode on the 7-axis from the \(2+2+1\) mode on the 5-axis; any higher slice is only a one-outlier lift. In conductor \(105=3\cdot5\cdot7\), there are \(1050\) instances of the first type and \(1260\) of the second at the same energy. This \(3,5,7\) pattern is a statement about the cyclotomic slice geometry, not a claim about Moore graphs or primality.

### Replay of the two local birth cases


```js
function exact(p,domain,target,E){
 let count=0;const A=[[0,0]];
 function rec(val){
  if(val>target)return;
  if(A.length===p){if(val===target)count++;return;}
  for(const v of domain){
    const extra=A.reduce((s,w)=>s+E([v[0]-w[0],v[1]-w[1]]),0);
    A.push(v);rec(val+extra);A.pop();
  }
 }
 rec(0);return count;
}
const v=[-1,0,1],lin=v.map(a=>[a,0]),hex=v.flatMap(a=>v.map(b=>[a,b]));
if(exact(5,lin,8,([a])=>a*a)!==0)throw Error('rank-one 5');
if(exact(7,lin,12,([a])=>a*a)!==70)throw Error('7 split');
if(exact(5,hex,16,([a,b])=>a*a+b*b+(a-b)**2)!==180)throw Error('3-5 triples');

```
