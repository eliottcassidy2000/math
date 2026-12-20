# The top selector wheel is governed by even chains and divisors

[Hardy's exact minimum through 61 selectors](https://github.com/eliottcassidy2000/math/blob/3a13c3e3813d741e53f4e0625da875ade982fb35/research/hardy-gilbreath-shared-selector-exact-wheel-through-61.md) tests the common displacement by components. At each of the two largest possible wheel sizes this reduces to an exact divisor test.

In the \(r\)-selector arrangement the anchors have offsets \(3jm,(3j+1)m\), \(0\le j\le r\), and each selector chooses \((3j+2)m\pm d\), \(0\le j<r\). Take \(p\in\{3r+1,3r+2\}\) prime and \(p\nmid m\), and put \(t=\|d/(3m)\|_p\), the least nonnegative circular distance of the normalized residue from zero. A mask covers all residues (so the wheel blocks that mask) **if and only if**
\[
 t=0,\qquad\text{or}\qquad t>0\ \text{and}\ 2t\mid r .
\]
In particular the prime \(p=3r+2\) has \(r\) odd and blocks some mask only when \(d\equiv0\bmod p\). For prime \(p=3r+1\), \(r\) is even, and the number of bad displacement residues at that wheel is exactly \(1+2\tau(r/2)\), where \(\tau\) counts positive divisors. For example at \(r=60\), the prime 181 excludes just 17 out of 181 residues.

## Why a full cover must swap in pairs

At \(p=3r+2\), the anchor residues and the unshifted selector centers partition the wheel. At \(p=3r+1\), the last anchor wraps to zero and repeats an anchor, but the same statement holds for the *distinct* residues. Thus exactly \(r\) holes remain, precisely the \(r\) unshifted selector centers. Affinely rescale by \(j=((x/m)-2)/3\) to make the holes and the labels of their original owners both the integer interval \([0,r-1]\).

With \(r\) selectors and \(r\) holes, covering requires a bijection on this interval. If \(t=0\) it is immediate. If \(t>r-1\) there are no eligible edges. Otherwise the only possible assignments are from \(j\) to \(j+t\) or \(j-t\) inside the interval: since \(p\ge3r+1\), no wrapped difference of size \(p-t\) lies in the interval. Each residue class modulo \(t\) forms a path, and a permutation of that path using only adjacent edges must swap the first two vertices, then the next two, and so on. This works precisely for even path length. If \(r/t\) is not integral there are paths of both consecutive lengths \(\lfloor r/t\rfloor\) and \(\lceil r/t\rceil\), so one fails. Otherwise all paths have length \(r/t\), and it must be even. Reflected residues \(d/(3m)=\pm t\) are distinct for each permitted \(t\). This gives the counts.

The two top wheels therefore have a simpler obstruction than general deficient-component matching. It does not settle the intermediate wheels or the all-\(r\) exact span, and it does not claim the templates occur on actual consecutive primes.

The component test independently matched the formula for all 17,722 displacement residues at qualifying wheels with (2le rle150).
