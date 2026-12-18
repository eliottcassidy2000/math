# A full Gilbreath sign tape detects reflection, at every width

The [width-eight reflected-moment veto](https://github.com/eliottcassidy2000/math/blob/38462f91199df0a9d600a98be128c4cdd076cb8e/research/riemann-gilbreath-symmetry-veto-width-eight-nine.md) and [width-nine symmetric-site tie](https://github.com/eliottcassidy2000/math/blob/c69978f2c376a378ef2642f8b9923470ed533946/research/gilbreath-symmetric-even-free-sites-force-a-tie.md) are consequences of three reflection identities valid at any width:

1. The complete sign tape of a vector of n gaps equals that of its reverse, ties included, **if and only if the gap vector is palindromic**.
2. A palindromic vector forces at least floor(n/2) ties in the triangle, and this number is attainable with positive integer gaps.
3. A strict sign tape and its reflected strict tape disagree in at least floor(n/2) cells; that bound too is attained. The unavoidable cells are exactly the central cells of the odd-length comparison rows.

A contiguous block of free sites has its entire internal comparison triangle inside the full triangle. Thus no choice of surrounding common pins can fix a reflection mismatch there. In particular **no distinct ideal Prouhet–Tarry–Escott pair obtained by reflecting one list to obtain the other** can ever give the same full tape on its contiguous free sites, even with ties allowed, regardless of how many exact moments it matches. Equal first moments fix the centroid, so palindromic gaps would make the lists identical. If a free list is individually symmetric about some center, it already forces floor((number of free sites−1)/2) ties, independently of its partner. These are structural vetoes, not prime-tuple claims.

## Forward and backward reflection

Absolute difference commutes with reversal of a row, while the signed comparison vector transforms by *negative reversal*. Thus a reflected pair has identical tape iff each comparison vector is antisymmetric. Starting at the singleton apex, work backwards: if a row's absolute differences are palindromic and its signs are antisymmetric, its **signed** differences are antisymmetric. Integrating them makes the original row palindromic: for each i the difference between the ith entry and its mirror is the sum of the signed differences from one position to the other, which is zero by antisymmetry. This proves the first claim; the converse is immediate. Every antisymmetric comparison row of odd length has a zero at the center. A strict row instead has a nonzero comparison there, and its reflected tape has the opposite sign at that cell.

## Sharp examples with no accidental ties

Construct palindromic rows backward from the singleton (0). Inductively require all entries of an even-length row to be positive, and those of an odd-length row to be positive except for a zero at the center.

* To lift an odd-length row to an even-length parent, give its adjacent differences opposite signs on the two sides, with the central difference zero. Choose the common central pair of the parent sufficiently large that all entries are positive.
* To lift an even-length row to an odd-length parent, put zero at the parent's center and integrate slopes that decrease toward the center from the left and increase from it on the right. All noncentral entries are positive.

These produce a chain with exactly the stated central zeros. Add a common constant to the top row if it is odd, making the starting gaps positive without changing their differences. This attains the tie count. Now perturb the top row slightly within the open chamber of its nonzero comparisons, breaking the central ties. A rational strict perturbation exists: on each possible signed branch, a comparison is a nonzero linear form (its outermost gap has coefficient ±1), and there are only finitely many branches. It avoids the finite union of their zero hyperplanes. Clearing denominators gives positive integer gaps. Reflection still agrees at every noncentral cell, since those signs stayed antisymmetric, and differs at every central cell. This attains the strict Hamming bound.

For example at six symmetric free offsets there are five internal gaps: at least **two** internal ties, not merely one. At seven reflected free offsets the strict comparison tapes disagree in at least **three** places. This screens reflected families before doing any pin search.
