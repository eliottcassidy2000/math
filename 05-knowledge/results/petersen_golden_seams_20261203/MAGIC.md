# When the three Latin symbols of a magic square of squares split into nine

Here a perfect square of squares means a three-by-three magic square of nine distinct positive integer squares. The question of its existence is open. The inherited cubic moment test excludes various parametric arrangements and the finite-field theory classifies certain residues at primes dividing the center. We determine the entire local condition at powers of five. [Prior magic-cycle results](../session143_magic_square_cyclic_bridges_20261103/magic_cycle/THEOREM.md) · [Woll, §§3–5, prime-level residue analysis](https://arxiv.org/html/1809.03067v3)

Write the center as \(m=e^2\). Every three-by-three magic square over the integers has the form
\[
 \begin{pmatrix}
 m+x&m-x-y&m+y\\
 m-x+y&m&m+x-y\\
 m-y&m+x+y&m-x
 \end{pmatrix}.
\]
The common line sum is \(3m\): sum the four lines through the center and subtract the total of the nine entries. Opposite pairs therefore sum to \(2m\); the two top corners then determine all entries. The square constraint is exactly that \(m\pm d\) be squares for all four offsets \(d=x,y,x+y,x-y\).

**PROVED over the 5-adic integers.** Let \(t=v_5(e)\) with \(e\ne0\), and let \(U^2\) be the unit squares of \(\mathbf Z_5\). The full set of allowed single offsets is
\[
 D_t=5^{2t+1}\mathbf Z_5\ \cup\!
          \bigcup_{j=0}^{t-1}5^{2j}U^2 .
\]
In particular \(D_0=5\mathbf Z_5\) and \(D_{t+1}=U^2\cup25D_t\). For \(v_5(d)<2t\), both numbers have valuation \(v_5(d)\) and opposite leading units. As \(-1\) is a square at five, both are squares precisely for an even valuation and square leading digit. A nonzero 5-adic integer is a square iff its valuation is even and its leading unit is 1 or 4 mod 5, by lifting a nonzero square root one digit at a time. For \(v_5(d)>2t\), both entries have the same unit square leading digit as \(m\). For equality, scale by \(5^{2t}\): a nonzero square residue \(1\) or \(4\) cannot be the midpoint of two square residues at any nonzero offset over \(\mathbf F_5\), by inspection of \(\{0,1,4\}\). This proves the formula including \(d=0\).

Call a board locally primitive if some entry is a 5-adic unit. If \(t=0\), exactly the pairs \(x,y\in5\mathbf Z_5\) work. If \(t>0\), up to interchanging \(x,y\), the exact condition is
\[
 x\in U^2,\qquad y\in D_t\cap5\mathbf Z_5.
\]
Some offset is a unit, so \(x\) or \(y\) must be. If both were units their residues would lie in \(\{1,-1\}\), and one of \(x+y,x-y\) would equal \(\pm2\) mod 5, outside \(D_t\). Conversely when \(x\) is the sole unit, both \(x\pm y\) have the same leading square digit as \(x\). This establishes sufficiency for all nine entries simultaneously *over* \(\mathbf Z_5\).

**The precision of the Latin square is determined by the other offset.** For a distinct integral square with \(t>0\), let \(h=v_5(y)\) for the nonunit offset after the swap. It is nonzero as an offset. At each modulus \(5,\ldots,5^h\) the array is a Latin square of order three on the three distinct residue symbols \(m,m+x,m-x\), each used once in every row and column. Either location of the unit gives this property directly in the displayed matrix. At the very next modulus \(5^{h+1}\) **all nine residues are distinct**. Each of the three former symbol classes now consists of its center and that center shifted by \(\pm y\). Distinct former classes already differ mod 5.

The permitted finite depths are exactly
\[
 h\in\{2,4,\ldots,2t-2\}\ \cup\ \{2t+1,2t+2,\ldots\},
\]
where the early even depths require square leading digit for \(y\). Every listed depth occurs over \(\mathbf Z_5\). In particular, if \(5\mid e\) exactly once, a primitive integral solution must retain the same three-symbol Latin arrangement all the way through **modulo 125**. The first possible modulus showing nine different entries is **625**. This condition survives arbitrarily far in the local ring, so it cannot alone exclude an integral magic square. For example \(m=25, x=1, y=125\) already demonstrates the sharp separation locally. The signs of the resulting rational integers are irrelevant to this 5-adic example.

On a Petersen fiber the five addresses admit affine changes of coordinates. On the magic board only the *square residue* predicate is transported through higher powers of five. Its first branching depth records arithmetic information absent from a Latin symbol table modulo five. [Affine Latin charts and their power traces](TRACES.md)

Run `python3 magic_check.py` from this directory. It checks all single offsets for precisions above the center valuation and enumerates locally primitive two-offset boards through modulus 625 for the specified center samples.
