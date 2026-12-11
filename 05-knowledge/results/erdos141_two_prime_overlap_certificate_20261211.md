# The two-prime certificate at the first shared wheel defect

At \(s=4\) in the [eleven-prime wheel](https://github.com/eliottcassidy2000/math/commit/c78700a22237c92033612c2b2ffcabb54b6b07b9), bank \(B=101\) has total separate capacity 30 for 30 protection-core gaps. The lack of one global assignment on this core is certified by just two named primes, with no search over the other choices.

In the normalized \(t\)-coordinate, prime 13 can attain its capacity three only by choosing one of
\[
 A=\{5,18,31\},\qquad B=\{9,22,35\}.
\]
Prime 17 can attain its capacity three only by choosing
\[
 C=\{1,18,35\},\qquad D=\{5,22,39\}.
\]
To read these lists, start with \(t\in[1,39]\) not divisible by four and exclude residue classes through the marks \(0,4,\dots,40\). Any capacity-three class for prime 13 must consist of a full three-term run \(t,t+13,t+26\), and similarly for 17. Direct substitution gives the two lists. All pairwise intersections across the two choices are nonempty:
\[
 A\cap C=\{18\},\quad A\cap D=\{5\},\quad
 B\cap C=\{35\},\quad B\cap D=\{22\}.
\]
The other five active small primes \(19,23,29,31,37\) have maximum capacity two, and fourteen primes from 41 to 101 have capacity one. Thus reaching 30 requires both triples and no shared point between them, impossible. At 103, use the ordered small-prime choices \(x_{13}=5,x_{17}=1,x_{19}=3,x_{23}=7,x_{29}=9,x_{31}=6,x_{37}=2\). Their allowed residue classes cover 15 gaps, leaving 15. The 15 active singleton primes from 41 through 103 can be assigned injectively to those gaps. This is a finite proof of the cutoff without reliance on the exhaustive replay.

The two local choices look independently binary, but the entire \(2\times2\) table loses a unit of coverage. The spare singleton created at 103 pays exactly for this lost unit on the core. That is a precise overlap version of the individually-removable versus jointly-coverable distinction, not a prime existence claim.
