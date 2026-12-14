# The second binary digit of Gilbreath is a forced Pascal triangle

The [anchored parity-onset test](https://github.com/eliottcassidy2000/math/commit/46ed51797a3119fabe6205d412b3e6a658cb2b5a) sees exact Pascal propagation modulo two. The [prime-3 twin mismatch](https://github.com/eliottcassidy2000/math/commit/1a6343259f0fcd0e30ec6edefb86032634b1f889) shows why another digit is needed: at the prefix ending at 31, the second edge values are 0 and 2 though every edge parity agrees. The exact second-digit lift is not homogeneous Pascal. It has a simple oriented source, visible only where opposite parities meet.

## The carry color

For a nonnegative height \(x\), let \(b(x)=x\bmod2\) and \(h(x)=\lfloor x/2\rfloor\bmod2\). For two neighbors,
\[
\begin{aligned}
 b(|x-y|)&=b(x)+b(y),\\
 h(|x-y|)&=h(x)+h(y)+\kappa(x,y)
 \qquad\text{over }\mathbb F_2,\\
 \kappa(x,y)&=(b(x)+b(y))\,b(\min(x,y)).
\end{aligned}
\]
Indeed \(|x-y|=x+y-2\min(x,y)\). The ordinary low-bit addition carry \(b(x)b(y)\) cancels the minimum term when the two parities coincide; when they differ there was no addition carry, so precisely an odd smaller neighbor contributes. Thus a carry-color cell has odd smaller input and even larger input. The bare mod-4 residues do not in general tell which input was smaller.

## Reflection and exact cancellation

In row \(r\) let \(H_r\) be its second-bit word XOR its reversal. For the word of carries on its edges, let \(\Gamma_r\) be that carry word XOR its reversal. Since binary Pascal difference \(D=1+S\) commutes with reflection as a shortening map,
\[
 H_{r+1}=D H_r+\Gamma_r,\qquad
 H_{r+u}=D^uH_r+\sum_{v=0}^{u-1}D^{u-1-v}\Gamma_{r+v}.
\]
Once the parity row is palindromic, \(\Gamma_r\) occurs exactly on reflected mixed-parity edge pairs where the two orderings disagree about which parity is smaller. Equal-parity edges never contribute. The left coordinate of the formula is the second-bit left/right edge mismatch. Each named carry at position \(i\) contributes only to depths at which the corresponding binomial coefficient is odd; several carries can cancel. This gives a sparse exact ledger, not a bound on the number of carries on the actual prime array.

**Boundary test.** Retain the whole spacetime carry record in the cone, compute its Pascal contributions to the edge readings, and XOR those out. The remainder is exactly the ordinary left boundary transform of \(H_r\), whose inverse is again Pascal modulo two. Thus this mark is sufficient to reconstruct the entrance high-bit defect, given the edge mismatch record. If every mirrored carry cancels, the familiar homogeneous parity proof applies to this digit; otherwise it need not. A completely homogeneous parity row begins a carry-free suffix, since its immediate descendant is parity zero.

**Two failure directions.** The admissible half-gap row \((2,1,3,2)\) is not symmetric modulo four, but its whole edges agree: both begin \((2,1,1,0)\). The high-bit defect is erased by carries. Conversely \((2,1,5,2)\) is palindromic modulo four, but already at the next depth its edge values are 1 and 3. Scaling this second example by 15 preserves that distinction modulo four and passes all prime wheels at width four. Thus neither a raw mod-4 palindrome nor its failure answers the mod-4 boundary question.

## Anchored witness and finite scope

At the prime prefix from 3 through 31 the first mismatch word \(H_0\), first two carry-defect words, and their resulting high-bit rows are
\[
\begin{array}{c|c|c}
r&H_r&\Gamma_r\\\hline
0&010000010&01000010\\
1&10000001&1000001\\
2&0000000&000000
\end{array}
\]
and all later rows are symmetric. Here the first source leaves the compulsory second-reading mismatch, while the second source cancels exactly its Pascal descendant. The relation is a signed comparison fact about the physical entries, not a residue coincidence alone.

I also compared the *first common suffix depths* modulo 2, modulo 4 and over the integers on the first 10,000 widths of the anchored half-gap array, by updating the right boundary with the next actual gap. The mod-4 depth equaled the integer depth throughout this finite scan. The mod-2 depth was strictly earlier only at width nine. Thus this extra color explains a real exception but did not eliminate a broad supply of shallow candidates in this range. It is not evidence that later widths behave the same. In the [Chase–Hunter–Tao model](https://arxiv.org/abs/2607.08712)'s terminology this is a precise extra spacetime observable, not a bound proving cooling or Gilbreath.
