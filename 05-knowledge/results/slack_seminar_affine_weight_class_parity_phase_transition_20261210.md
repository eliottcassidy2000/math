# Affine weight classes have an exact three-stage parity transition

In the [linked parity hierarchy](slack_seminar_marked_deletion_parity_hierarchy_logarithmic_recovery_20261210.md), suppose a weight class is an affine flat \(C=x+V\) of dimension \(r\ge1\) in a binary dependency code, with \(x\notin V\). Let depth \(s\) mean that all consistent deletion ledgers on at most \(s\) sites are available, and keep the XOR read vectors from that class. Their span is exactly
\[
\begin{array}{c|c}
\text{depth}&\text{span from this class}\\\hline
s<r&0\\
s=r&V\\
s\ge r+1&\langle x,V\rangle .
\end{array}
\]
So there is a full intermediate stage in which all within-class directions are recovered but the location of the affine flat is still invisible to this parity mechanism.

Indeed each junction condition (word has bit one at a selected site) restricts the affine flat by one linear equation, so a junction of at most \(s-1\) conditions is empty or has dimension at least \(r-s+1\). The XOR of an affine flat of dimension at least two is zero. At depth \(r\) the possible nonzero sums are the differences of two points. Choose coordinates whose linear parts form a basis on \(V\) (these exist because coordinate functions separate \(V\)). Delete one equation at a time from that coordinate basis: the XOR of a two-point fiber is one of the dual direction vectors, giving all of \(V\). At depth \(r+1\) the full independent set of conditions picks one point of \(C\); its XOR adds the offset. This proves equality at all three stages.

## Compact realizations by actual affine-dependency codes

One can realize this sharp transition as a whole weight class of a valid affine-dependency code for every \(r\ge2\), using at most \(2r+5\) sites, not just in an abstract constant-weight trade.

For \(z\in\mathbb F_2^r\), append its parity to make an even word \(c(z)\) on \(r+1\) positions. Form the linear code
\[
D=\{(c(z),\ c(z)+b\boldsymbol 1,\ b\boldsymbol 1_e):z\in\mathbb F_2^r,\ b\in\mathbb F_2\},
\]
where \(e\in\{0,1,2,3\}\) is chosen so that \(r+1+e\equiv2\pmod4\). The \(b=0\) slice has weights divisible by four and minimum nonzero weight four. The \(b=1\) slice has constant weight \(r+1+e\), which is even and at least four for the specified \(r\). It is therefore an entire, uniquely identified weight class of an even code with minimum distance at least four, so the code gives a configuration of distinct affine sites. Its \(b=1\) class is a translate of the \(b=0\) subspace, and has exactly \(2^r\) words. The parity read needs the full \(r+1=1+\log_2|C|\) marks for the offset.

The length \(2r+2+e\) is within three sites of a universal lower bound for any constant-weight affine \(r\)-flat of minimum pairwise distance four: the signed counts of each nonconstant Boolean linear form in its coordinate functions must balance, by Fourier independence on the parameter space. Pair each nonconstant coordinate form with a complemented copy, obtaining say \(b'\) pairs. On differences, the effective binary direction code on \(b'\) pair labels has dimension \(r\) and minimum distance at least two, so \(b'\ge r+1\). Thus there are at least \(2r+2\) varying sites. The construction uses exactly that many varying sites for the class, and adds only the constant marker block to avoid collision with the other weights.
