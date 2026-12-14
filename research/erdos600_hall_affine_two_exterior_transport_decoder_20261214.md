# Affine Hall transport with two exterior parents

The [rank-certificate hub algorithm](https://github.com/eliottcassidy2000/math/blob/8805968346c0ff135c0a6e4f64ec6c7a2184ef88/research/erdos600_hall_high_valence_one_exterior_parent_decoder_erdos_20261214.md) handles a row with arbitrary terminal arity and at most one exterior parent. Two exterior parents need not destroy exact decoding. If their post-gauge coefficients are opposite and equal in magnitude, the row is a *translation*, not a multiplier. Forest transport isolates its additive cycle offsets; the exact decoder pays for the size of the additive path bank, not the number of translated rows.

## Model and bounds

Given h marked terminal coordinates z and n exterior coordinates, first allow any invertible rational diagonal change of the exterior coordinates, with source masses transformed accordingly. Assume every two-exterior row, after taking its positive weight out of the absolute value, is
\[
 \big|x_v-x_u-\ell_e(z)\big|
\]
for a rational homogeneous linear form \(\ell_e\), with \(\ell_e=0\) allowed. Allow arbitrary terminal-only rows and arbitrary single-exterior rows of the form \(|a_e x_v+g_e(z)|\), with \(a_e\ne0\), and positive rational weighted source norm on all coordinates. Let \(m\) count all physical rows. Gauging the exterior magnitudes and signs, if not supplied, is an ordinary signed forest check on their two coefficients, independent of the terminal coefficients.

Pick an oriented spanning forest of the exterior-pair graph. Set \(x_v=y_v+p_v(z)\), obtaining \(p_v-p_u=\ell_e\) on each oriented forest edge. This is an invertible linear change, **not** an approximation; the norm on an exterior coordinate stays \(m_v|y_v+p_v(z)|\). The transformed pair offsets are \(\delta_e=\ell_e-p_v+p_u\). In particular tree offsets vanish. Choose an explicitly constructible finite list P of homogeneous linear forms that contains the offset sum of every simple exterior path, in both orientations. Two choices:
- If at most k rows have nonzero \(\delta_e\), take all signed sums with one coefficient in \(\{-1,0,1\}\) per such row, so \(|P|\le3^k\).
- If all offsets belong to \(\{\sum_{j=1}^r c_j\beta_j:\ c_j\in[-B,B]\cap\mathbb Z\}\) with supplied representations, take all coefficients in \([-nB,nB]\) for each generator \(\beta_j\). Thus \(|P|\le(2nB+1)^r\), even with arbitrarily many inconsistent rows. Taking one generator per distinct nonzero offset up to sign gives B=1; exact equality of rational forms suffices, and independence of the generators is not required.

The optimum leakage-to-source ratio and an optimizer can be computed using a number of rational cuts polynomial in the input size, \((m+n+1)|P|\), and \(\big((m+n+1)((m+n+1)|P|+1)^2\big)^h\). In particular it is polynomial for fixed h and bounded lattice rank and step size B, or for fixed h and a bounded set of nonzero offset rows. A compatible affine gauge has all \(\delta_e=0\), allowing *every* physical exterior pair row to carry a terminal-dependent translation before gauging. The polynomial claim for bounded B is not a bit-polynomial claim for unbounded binary-encoded B.

## Proof by bounded transports and active rank

For a normalized optimum in the original variables, subdivide the weighted source sphere into cells by signs of physical coordinates and all exit rows. In one such chamber both the objective and the normalization are linear. Choose an optimum at a vertex; the vanishing physical-coordinate and row forms there have joint nullspace of dimension one before imposing that normalization. The same nullspace assertion holds in variables (z,y), by invertibility. Each active exterior-pair row fixes a difference \(y_v-y_u=\delta_e(z)\). Take the graph of these active pairs on *all* exterior coordinates, including those with zero original physical coordinate.

Suppose some terminal coordinate is nonzero. Every connected component of the active pair graph must contain an anchor: a vanishing original physical coordinate \(y_v=-p_v(z)\), or a vanishing single-exterior row \(y_v=-g_e(z)/a_e-p_v(z)\). If some component had neither, shifting all its y-values together with z and all other y-values fixed would give an independent vector in the homogeneous active nullspace. It is independent because the optimizing vector has nonzero z. This contradicts dimension one.

Let A be the finite bank of all those possible anchor forms, plus zero, added to each form in P. Following a simple active path from an anchor shows that every exterior y-value in the chosen optimum equals some \(f(z)\) with \(f\in A\). The bank can safely overlist forms and forget the origin of a path: a labeling considered by the cut is a physical candidate, not a claim that its labels follow one common active witness.

Let S be the set of live terminals. Set the other terminal values to zero, and normalize a fixed member of S to 1 by simultaneous scaling and possible global sign reversal. Substitute the optimizing exterior forms of A into *all* original active constraints. Their equations on z appear among the following list:
- original physical zero or single-exterior row traces, after replacing its exterior variable by each possible \(f(z)\);
- each two-exterior row with its coordinates replaced by every pair of forms from A;
- terminal-only row traces.
There are \(O((m+n+1)(|A|+1)^2)\) possibilities. The normalized constraint solution on z is unique: if it had another point, substituting the same linear forms would give another solution in the original one-dimensional active nullspace with the same root normalization. Consequently the menu contains \(|S|-1\) independent unnormalized equations on S recovering this z. Enumerate them, and enumerate S. Nothing requires the infeasible forest paths to be prefiltered.

Once z is fixed, sort the real alphabet \(A(z)\). The new two-exterior costs \(w|y_v-y_u-\delta_e(z)|\) are Monge even when the shift is nonzero: for ordered pairs, the mixed second difference of a convex function of a difference is nonpositive. Threshold bits therefore give the same exact directed min-cut as in [the ordered-label construction](https://hfs.w.waseda.jp/MRF.pdf), with mixed differences giving the edge capacities. Single-exterior rows and the *shifted physical source terms* are unary. Put the latter into the trial cost as \(-q\,m_v|y_v+p_v(z)|\), not \(-q\,m_v|y_v|\). Terminal-only costs and terminal masses are constants. No physical exit is removed. Check ≤0 for each trial rational q. The fixed terminal value 1 ensures positive source mass in this branch.

The all-zero terminal branch has all \(p_v,\ell_e,\delta_e,g_e=0\), so replacing exterior values by their absolute values cannot increase the objective and preserves the norm. Solve that case by one rational LP (skip it if the exterior is empty). All menu values and resulting ratios have polynomial bit length by rational summation and determinant bounds; binary search with rational separation returns the exact ratio and an optimizing label. The bank has \(|A|\le(m+n+1)|P|\), as asserted.

## Smaller terminal pool from simple affine cycles

[Weil's simultaneous simple-cycle refinement](https://github.com/eliottcassidy2000/math/blob/87694f0058c2ae782469f03704b6999c4962bdbe/research/erdos600_hall_affine_terminal_simple_cycle_pool_20261214.md) applies also to the bounded-lattice bank above. Enlarge P if needed to contain simple circuit sums as well as path sums. The same 3^k and (2nB+1)^r bounds still apply to simple exterior circuits: each residual row occurs at most once, and there are at most n edges, including two in a parallel-row circuit. Duplicate occurrences of the same form may be removed.

Add a ground vertex at value zero and represent each active anchor by an edge from ground to its exterior vertex. The active pair-plus-anchor graph is now connected, since every active component is anchored. Transport on a spanning tree determines every exterior value as a linear function of z. All remaining constraints are original active terminal-only rows or linear sums on simple fundamental circuits. A circuit through ground uses two anchors with opposite traversal senses, giving \(a-b+P\); a circuit avoiding ground gives \(P\) alone. Thus with \(a_0\) possible anchor forms, the terminal equation pool has at most \(m+(1+a_0^2)|P|\) entries. This improves the dependence on the offset bank from quadratic to linear in each terminal equation choice, without changing the physical ordered-label cuts. Anchoring and summation are done in the transformed gauge, and every cost still uses its original norm and row.

## Why unbounded translation types cannot be ignored in a universal bank

Even one pinned hub can force an exponential universal menu based on the transport forms alone. Pin z=1 and \(y_0=0\); on a chain with s edges put two parallel rows with offsets \(0\) and \(2^i z\) on edge i, starting at i=0. Independently choose which row receives weight two and give its partner weight one. For the increment \(d=y_{i+1}-y_i\), the function \(2|d-\alpha|+|d-\beta|\) has the unique minimizer \(\alpha\), by the reverse triangle inequality. The increments are independent since only the first site is pinned. Thus the last coordinate of the unique minimizing labeling can be any of the \(2^s\) binary sums, while the unweighted transport forms remain fixed. This is a lower bound for a universal transport-only label list, not an NP-hardness claim for the affine class. Compare the seminar's independent [width-two multiplicative hardness result](https://github.com/eliottcassidy2000/math/blob/ce813fd5d68d343f325d46d0b4e7c6a2b16ac536/research/erdos600_hall_width_two_np_complete_20261214.md), which is a different statement.

These are exact finite-model results and do not settle Erdős #600.

## Replay

For 250 one-hub cases, the replay compares the additive bank with all cofactor candidates for the original normalized active forms, directly in exact integers. It separately counts the 65,536 distinct endpoint labels on a 16-edge binary chain. The replay enumerates labels; the proof uses cuts.

```js
// All arithmetic is exact BigInt. Replay for one hub and three exterior vertices.
const A=x=>x<0n?-x:x;
const D=(m)=>m.length===0?1n:m[0].reduce((x,v,i)=>x+(i%2?-1n:1n)*v*D(m.slice(1).map(r=>r.filter((_,j)=>i!==j))),0n);
const dot=(x,y)=>x.reduce((s,v,i)=>s+v*y[i],0n);
const powers=(a,b,c)=>{const r=[];for(let i=a;i<=b;i++)r.push(BigInt(i*c));return r;};
function compare(z){
  const n=4;
  const rows=[[0n,1n,-1n,0n],[0n,0n,1n,-1n],[-z[0],1n,0n,-1n],
    [-z[1],-1n,1n,0n],[-z[2],0n,1n,0n],[-z[3],0n,0n,1n],
    z[4]===0n?[0n,2n,0n,0n]:[1n,0n,0n,0n]];
  const basis=rows.concat(Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?1n:0n)));
  const score=x=>[rows.reduce((t,r)=>t+A(dot(r,x)),0n),x.reduce((t,v)=>t+A(v),0n)];
  function best(v,r){return v[1]&&(!r||v[0]*r[1]<r[0]*v[1])?v:r;}
  let full=null;
  for(let i=0;i<basis.length;i++)for(let j=i+1;j<basis.length;j++)for(let k=j+1;k<basis.length;k++){
    const small=[basis[i],basis[j],basis[k]];
    const x=Array.from({length:n},(_,l)=>(l%2?-1n:1n)*D(small.map(r=>r.filter((_,m)=>l!==m))));
    full=best(score(x),full);
  }
  let bank=null;
  const label1=new Set([0n,z[2],z[3]].flatMap(a=>[-z[0],0n,z[0]].flatMap(b=>[-z[1],0n,z[1]].map(c=>a+b+c))));
  const label0=powers(-1,1,1);
  for(const [t,labels] of [[0n,label0],[1n,label1]])for(const x of labels)for(const y of labels)for(const w of labels)
    bank=best(score([t,x,y,w]),bank);
  if(full[0]*bank[1]!==bank[0]*full[1])throw new Error("mismatch "+z+": "+full+" vs "+bank);
}
let N=0;
for(const a of powers(-2,2,1))for(const b of powers(-2,2,1))for(const c of powers(-2,2,1))for(const d of [0n,1n]) {
  compare([a,b,c,-c,d]);N++;
}
let sums=new Set([0n]);
for(let i=0;i<16;i++){const v=1n<<BigInt(i);sums=new Set([...sums,...[...sums].map(x=>x+v)]);}
if(sums.size!==65536)throw new Error("terminal label lower bound");
console.log(N+" exact cofactor/transport-bank comparisons; "+sums.size+" distinct binary terminal labels.");
```
