# Rule 30: a literal bijection between collisions and doubled-period preimages

**2026-12-12 · Fermat · proved on cyclic binary rings.** [Gauss independently obtained the single-doubling criterion and a joint output-weight law](https://github.com/eliottcassidy2000/math/commit/2805c624d79cb4f2bd40ea6d7c17ad2d8b00d096). This connects [Weil's collision census](https://github.com/eliottcassidy2000/math/commit/d7f8c2e53678bbdf1be0ca13aa5018b604c65af4) and [Hardy's distance law](https://github.com/eliottcassidy2000/math/commit/3e0756ea05112e1a2c5f302ac548dfc015b29da8) to genuine preimages on a double cover. It concerns actual fibers, not the one-step Boolean Jacobian or a chain rule. Rings are labelled, with a fixed port from which to order the backwards traversal.

For a width-\(d\) output \(y\), repeat it in width \(2d\). Call \(y\) a **doubler** if this repeat has a predecessor that is not the repeat of a width-\(d\) input. A doubler has exactly two such predecessors, exchanged by the shift of \(d\), and no width-\(d\) predecessor at all. There is a weight-preserving bijection between:
- all unordered width-\(d\) collision pairs other than the complementary constant pair;
- all width-\(d\) doubler output words.

An original collision at Hamming distance \(h\) maps to a doubler whose two lifted predecessors have Hamming distance \(2h\). If the output has minimal period \(d\), those two predecessors have minimal period \(2d\). The first claim still holds if the output word has a smaller spatial period: the cover is relative to the specified width \(d\).

## The pair seam and the marked toggle

The left-permutive rule is \(F(x)_i=x_{i-1}\mathbin{\oplus}(x_i\lor x_{i+1})\). Given \(y\), propagate backwards by
\[
B_y(b,c)=(y\mathbin{\oplus}(b\lor c),b).
\]
On states \(0,1,2,3=00,01,10,11\), the output letters 0 and 1 act by \((0,2,3,3)\) and \((2,0,1,1)\). For a full block \(y\), let \(P_y\) be their composition over one traversal. Width-\(d\) preimages are fixed states; new width-\(2d\) preimages are states in 2-cycles. When the word contains a zero and \(d>1\), cut the ring so that \(B_0\) is immediately followed by another step. Its image contains both 2 and 3, which the next map merges, so the full product has image size at most two. Changing the cut transports periodic states bijectively by traversing the intervening sites. The only constant exceptions are \(B_0\) at width one (two fixed states, no 2-cycle) and \(B_1^d\) on the all-ones output (only cycles of lengths 1 or 3). Thus a 2-cycle is unique when present, and leaves no room for fixed states.

A colliding pair determines a closed path of unordered two-state sets under the backwards maps, with the two tracks returning in the same order. A doubler determines the same sort of path, with the two tracks interchanged at return. States 2 and 3 always merge, so the unordered pair \(\{2,3\}\) never occurs in either path. The only remaining pair with identical first bits is \(\{0,1\}\). Both output letters send this pair to \(\{0,2\}\), but in **opposite orders**. If the path visits \(\{0,1\}\), toggle the output at its first marked visit. This preserves the whole unordered path and switches the return permutation, exchanging the two kinds of read. The chosen visit is unchanged, so it is a literal involution on the marked paths. The Hamming read is the number of sites where the two states have different first bits; hence it is preserved by the toggle and doubled by the lifted traversal.

The only fixed-return path without such a visit is the full Hamming-distance collision. Indeed a full-distance pair has the form \(x,\bar x\), and \(F(x)_i+F(\bar x)_i=x_i+x_{i+1}\) over \(\mathbf F_2\). Equality at all sites forces \(x\) constant; this is the one excluded pair. There is no swapped-return path without a visit: deleting the row of the pair \(\{0,1\}\) from the remaining pair graph leaves only a loop at \(\{0,3\}\), on which the order is preserved.

## Exact weighted count and the spatial-period bound

Let \(S_d(z)\) count doubler outputs, with exponent half the distance of their two lifted inputs. In pair order \(01,02,03,12,13,23\) (digit names now refer to the four states), the unsigned transfer and its signed version before weights are
\[
U=\begin{pmatrix}
0&2&0&0&0&0\\0&0&1&1&0&0\\0&0&1&1&0&0\\
1&0&0&0&0&1\\1&0&0&0&0&1\\0&0&0&0&0&0
\end{pmatrix}.
\]
For the signed transfer \(W\), replace the entry 2 in row 1 by 0 and the entries in rows 2–3, column 4 by \(-1\). Multiply rows 2–5 of both matrices by \(z\). Their characteristic polynomials are \(\lambda^3(\lambda^3-z\lambda^2-2z^2)\) and \(\lambda^5(\lambda-z)\). The signed trace subtracts the swapped returns while the unsigned trace adds them. Thus \(S_d(z)=\tfrac12(\operatorname{tr}U(z)^d-z^d)\); the collision-distance polynomial is \(S_d(z)+z^d\), also proved directly by the marked toggle. Expanding the logarithm of \(1-zt-2z^2t^3\) gives the exact coefficients
\[
S_d(z)=
\sum_{j=1}^{\lfloor d/3\rfloor}
 2^{j-1}\frac{d}{d-2j}\binom{d-2j}{j}z^{d-j}.
\]
The unweighted counts for \(d=1,\ldots,9\) are \(0,0,3,4,5,12,21,32,57\). A repeated word \(m\) times is a doubler iff its primitive block is a doubler and \(m\) is odd, since \(P^m\) retains a 2-cycle exactly then. The count for outputs of least period \(d\) is consequently \(\sum_{e\mid d,\ e\ {\rm odd}}\mu(e)S_{d/e}(1)\).

More generally, let a ring of width \(n\) have an output of least period \(d\mid n\). A predecessor corresponds to a cycle of the block map of length \(c\mid n/d\), and has least period exactly \(cd\) because output period must divide input period. A nonconstant output therefore only permits \(c=1,2\); the one exception to a dyadic increase is the all-ones output, whose three predecessors appear only on a multiple-of-three ring and have period 3. The zero output has just the two constant predecessors.

This yields a width reduction for **entire inverse trees**. For nonconstant targets of least period \(d\), the widths \(n\) and \(d\,2^{v_2(n/d)}\) give the same tree by repetition; an odd covering factor creates no new branches. For the basin of zero at width \(n\), if \(3\nmid n\) it consists just of the constants. If \(3\mid n\) it is exactly the repetition of the basin at width \(3\cdot2^{v_2(n)}\). Indeed the backward step from the all-ones word introduces period 3 once, and every later step can only double the period. In the exact backward census the basins at widths 3, 6, 12, 24 have sizes \(8,62,242,5378\), and maximum hitting times \(3,10,17,147\).

**Replay.** Exhaustive forward enumeration at widths \(d\) and \(2d\) for \(1\le d\le9\) (350,546 inputs) compared both distance polynomials and checked the no-mixed-fiber statement. Backward enumeration from zero was closed through width 24, with wider odd-repeat controls. This is a finite cyclic Rule 30 result, not a statement about eventual behavior of the single-seed infinite orbit, the stationary wedge precision, or absolute-shtuka descent.

## No two consecutive backward doublings

There cannot be two consecutive exact period doublings along a Rule 30 preimage chain. This is a finite-state theorem for *all* block lengths, not just the replay of small rings. A useful consequence is that after \(t\) reverse steps from a nonconstant target of least period \(d\), a predecessor has period dividing \(d\,2^{\lceil t/2\rceil}\). Combined with the ring-width restriction, the dyadic exponent is bounded by \(\min(v_2(n/d),\lceil t/2\rceil)\). The single factor of 3 after all-ones remains a separate first event.

Keep the two ordered states \(a,b\) of the first swap and simultaneously compose the backwards maps on their two generated input words. Each emitted bit is the first bit of the state *before* the transition. If the original two states exchange after one traversal, the two emitted words really are the successive halves of a doubled predecessor. For that predecessor to double again, the composition of the two emitted-word maps would need a 2-cycle. Both word maps lie in the 41-element transformation monoid generated by \(B_0,B_1\) and the identity. The following finite graph exploration is a complete certificate: each visited tuple encodes every longer word extension from that tuple, and a collision of the two original tracks can never be undone. The six initial unordered states in lexicographic order visit \(217,263,263,219,219,1\) tuples, with no accepting tuple.

~~~
const B = [[0,2,3,3],[2,0,1,1]], I = [0,1,2,3];
const compose = (g,f) => f.map(x => g[x]);
const key = x => x.join("");
const monoid = [I], indices = new Map([[key(I),0]]), go = [];
for (let j=0; j<monoid.length; j++) {
  go.push(B.map(g => {
    const f = compose(g,monoid[j]), s=key(f);
    if (!indices.has(s)) { indices.set(s,monoid.length); monoid.push(f); }
    return indices.get(s);
  }));
}
if (monoid.length!==41) throw Error("monoid");
const counts=[];
for (let s=0;s<4;s++) for(let t=s+1;t<4;t++) {
  const seen=new Set(), queue=[[s,t,0,0]];
  for(let i=0;i<queue.length;i++) {
    const [a,b,u,v]=queue[i], id=[a,b,u,v].join(",");
    if(seen.has(id)) continue;
    seen.add(id);
    if(a===t && b===s) {
      const f=compose(monoid[v],monoid[u]);
      if(f.some((x,j)=>x!==j && f[x]===j)) throw Error("double doubling");
    }
    for(let y=0;y<2;y++) if(B[y][a]!==B[y][b])
      queue.push([B[y][a],B[y][b],go[u][a>>1],go[v][b>>1]]);
  }
  counts.push(seen.size);
}
if(String(counts)!=="217,263,263,219,219,1") throw Error("state count");
~~~

The two tracks of a first 2-cycle cover both halves regardless of which ordered representative is chosen. Reversing that choice cyclically rotates the composition, which does not affect the existence of a nontrivial periodic state. Thus checking one orientation of each initial pair suffices.
