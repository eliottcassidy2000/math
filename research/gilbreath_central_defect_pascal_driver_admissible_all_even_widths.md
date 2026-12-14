# One central defect gives primitive admissible resets at every even width

The [even-palindrome obstruction](https://github.com/eliottcassidy2000/math/commit/a69ec87e1a1db1e5ab21647d1998272dbf4a6fe3) makes every wheel-admissible even palindrome useless for the first two normalized heights. Break symmetry at exactly the middle pair, keeping every other half-gap equal. At every even width at least four and on either normalized parity rail, this gives a positive primitive packet passing the full prime wheel whose physical common driver word resets the first pair **to one**. A binary Pascal count gives the exact number of active drivers.

## Physical driver word

For \(m\ge2\), \(a>b>0\), take the \(2m\) half-gaps
\[
             (a,\ldots,a,\ a-b,\ a+b,\ a,\ldots,a),
\]
with the two modified entries at indices \(m-1,m\), counted from zero. The first absolute-difference row is palindromic (nonzero entries \(b,2b,b\)), so the two edge drivers agree at every depth, including depth zero where both are \(a\). Starting at depth two all entries are 0 or \(b\); at depth two specifically the nonzero entries are at indices \(m-3,\ldots,m\), restricted to the actual row. Thereafter division by \(b\) turns absolute difference into Pascal addition in \(\mathbb F_2\). At depth \(j\ge2\) the left edge is therefore
\[
 e_j=b\sum_{i=m-3}^{m}\binom{j-2}{i}\pmod {2b}
     =b\left(\binom{j+1}{m}\bmod2\right),
\]
where \(e_j\in\{0,b\}\) and binomials outside their natural range are zero. The four-coefficient sum is multiplication by \((1+z)^3\) over \(\mathbb F_2\). The same formula at \(j=1\) follows directly from the first row, including \(m=2\).

Let \(h=\lfloor\log_2 m\rfloor\). The total number of \(b\)-drivers is
\[
                       K=2^{h+1-\mathrm{popcount}(m)}.
\]
Indeed the odd \(\binom{k}{m}\) for \(k\le2m\) are exactly \(k=m+u\) with \(u\) supported on the zero bits of \(m\) below its highest bit: factor \((1+z)^k\) into the dyadic factors over \(\mathbb F_2\). All those \(u\) are less than \(2^h\); any higher bit in \(u\) would exceed the permitted range. Thus the word, after deleting zeros, is \(a\) followed by \(K\) copies of \(b\). For example \(m=8\) gives eight active repeats, while \(m=7\) gives one. The triangle retains only one local defect but the edge response depends on all bits of the width.

## Exact wheel condition and construction

Divide the prime offsets by two, which does not affect an odd-prime wheel test. Relative to the constant row every offset is unchanged except the middle offset \(ma\), replaced by \(ma-b\). For an odd prime \(q\le2m+1\):
* If \(q\mid a\), there are at most two residues, so the packet is admissible.
* Otherwise the original arithmetic-progression offsets cover all residues. Removing the middle point removes its residue iff \(q>m\), because a repeat would be at index \(m+q\) or \(m-q\). When \(q>m\), putting the point back at \(ma-b\) restores the missing residue iff \(q\mid b\).

Consequently the necessary and sufficient wheel condition on this family is \(q\mid a\) for odd \(q\le m\), and \(q\mid a\) or \(q\nmid b\) for odd \(m<q\le2m+1\). Larger primes cannot obstruct. This extends the width-four criterion, which had no compulsory small odd prime dividing \(a\).

For the normalized entrance \(\{p,p+2\}\), \(p\in\{0,1\}\), take \(a=Kb+p+1\). The first fold sends it to \(\{Kb-1,Kb+1\}\); the \(K\) nonzero later folds lower its midpoint by \(b\) until the last merges it to 1. Let \(P\) be the product of odd primes up to \(2m+1\). Since \(K\) is a power of two, choose a positive \(b\) satisfying \(Kb\equiv-(p+1)\pmod P\), and take it odd if \(p=1\). Then \(P\mid a\), and \(\gcd(a,b)=\gcd(p+1,b)=1\), so the packet is primitive. The exact wheel criterion often permits smaller choices. For example width six admits \((3,3,1,5,3,3)\) at \(p=0\) and \((3,3,2,4,3,3)\) at \(p=1\); their left and right drivers are respectively \((3,0,2,0,0,0)\) and \((3,0,1,0,0,0)\).

This constructs actual integer difference triangles and checks every local prime obstruction, but does not assert occurrence of the constructed packets among consecutive primes. In particular it does not remove the prime-3 anchor.
