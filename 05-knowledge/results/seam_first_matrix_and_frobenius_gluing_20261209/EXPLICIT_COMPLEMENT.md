# The extra free port is exactly a complement, not extra signal

In the explicit conductor-five example let P3 use residue transition 3. The direct sum of the two projective seams has transition diag(2,3). This already lifts to the integer determinant-one matrix
\[
 G=\begin{pmatrix}2&5\\5&13\end{pmatrix}.
\]
Thus P2⊕P3 is free: turn its first coordinates by G^-1 and keep the second coordinates. This does not trivialize P2 alone. It makes the minimal width-two free signal flow completely explicit.

Let E0=diag(1,0). In the resulting free basis, the projection onto the true one-port seam has branch matrices
\[
 E_1=G^{-1}E_0G=\begin{pmatrix}26&65\\-10&-25\end{pmatrix},\qquad
 E_2=E_0.
\]
They agree mod 5 and form an idempotent E over the glued ring. Its image is P2, although every branch image is a free line. With the columns and rows A_i,B_i from the example, put
\[
 \widetilde A_1=[A_1,0]G,\quad \widetilde A_2=[A_2,0],\qquad
 \widetilde B_1=G^{-1}\binom{B_1}{0},\quad \widetilde B_2=\binom{B_2}{0}.
\]
The residues match, and the exact factorization is \(C=\widetilde A E\widetilde B\). This is not a width-two phenomenon on either branch: the second port is used only to complete a globally free coordinate frame.

Thus there are three operationally different answers to "how many ports?": local rank one, a globally glued projective rank-one state, and a globally free coordinate system of width two. Moving between these answers without saying which meaning is used can create an apparent contradiction. The elementary matrix lift G is an explicit, verifiable way to complete the seam without altering either observed branch output.
