# Coherent seven-term octahedral representations across shell boundaries

Put \(O(a)=(2a^3+a)/3\) for integer \(a\ge0\). A path chooses one multiset of at most seven positive octahedral numbers at each successive height. Consecutive multisets must share a positive term. Zeros may pad a multiset for computation.

**PROVED from the cited six-term certificate.** Such paths cover each of the integer intervals
\[
 [1,79],\qquad
 [80,\,33{,}009{,}389{,}964{,}379{,}308{,}197{,}460{,}551{,}297{,}024{,}665{,}374].
\]
The step from 79 to 80 is impossible. The larger endpoint also extends the prior seven-term existence certificate by \(L_6+1\), where
\[
 L_6=26{,}968{,}026{,}561{,}990{,}563{,}371{,}501{,}905.
\]
We use the previous result that every height from 310 through \(L_6\) has a representation with at most six terms. The independent finite work below stops at 39,192. [Six-term certificate and prior seven-term endpoint](../pollock_trillion_seed_small_form_20261203/README.md).

## A bounded negative side for the transition

Write \(g(a)=O(a+1)-O(a)=2a(a+1)+1\). For every integer \(0\le d\le L_6\), there are nonnegative integers \(P,E\), each a sum of at most five positive octahedral numbers, satisfying
\[
                 d=P-E,\qquad 11{,}580\le E\le39{,}192.            \tag{1}
\]
To construct them, subtract the largest admissible octahedral number four times, admitting 0. If a residual is bounded by \(M\) and \(O(i)\le M<O(i+1)\), its next greedy residual is at most \(g(i)-1\), by monotonicity of the gaps. Starting with \(L_6\), the successive ceilings are
\[
 235{,}680{,}478{,}882{,}463{,}164,\quad
 999{,}936{,}980{,}280,\quad
 262{,}044{,}724,\quad 1{,}073{,}112 .
\]
For the final residual \(r\), take the *least* \(O(t)\ge r+11{,}580\). The largest intervening gap through \(1{,}073{,}112+11{,}580\) is \(O(118)-O(117)=27{,}613\). Consequently \(E=O(t)-r\) lies in (1). Each integer of this short interval is a sum of at most five octahedral numbers. The replay proves this directly by five bitset convolutions. The four greedy terms and \(O(t)\) give \(P\).

The upper cutoff on \(d\) enters only when bounding the fourth greedy residual. The construction works for another cutoff whenever its corresponding overshoot interval has been covered by five terms.

## Making all the choices compatible

Use the positive common term \(C=O(8)=344\) and starting index \(a_0=1000\). For each \(a_0\le a\le A=3{,}672{,}058{,}452{,}828\), apply (1) to \(d=g(a)-1\), obtaining \(P_a,E_a\). Cross from anchor \(O(a)\) to anchor \(O(a+1)\) at the consecutive heights
\[
 N_a=O(a)+C+P_a=O(a+1)+C+E_a-1,
 \qquad N_a+1=O(a+1)+C+E_a .
\]
Use the first expression for \(N_a\) and the last for \(N_a+1\). Both representations contain \(C\) and use at most seven terms. From height \(N_{a-1}+1\) through \(N_a\), keep \(O(a)\) everywhere. Its needed residuals increase consecutively from \(C+E_{a-1}\) through \(C+P_a=C+g(a)-1+E_a\). The endpoints exceed 309, are in increasing order since \(g(1000)>39{,}192+344\), and lie below \(L_6\) since
\[
 L_6-g(A)=12{,}089{,}052{,}201{,}080>39{,}192+344 .
\]
The six-term certificate covers all intermediate residuals. Arbitrary choices there keep \(O(a)\). At the two bridges either neighboring choice shares the designated anchor. Thus a *single sequence* of multiset choices works along the whole interval.

For the beginning, the finite replay propagates the set of possible positive rows at each layer from 1 through 79, and independently from 80 through 311. At 311 the second component reaches a representation containing 1. Keep 1 thereafter, using the six-term bound for the residual, until \(M=O(1000)+344+1\). The particular representation \(\{O(1000),344,1\}\) at \(M\) switches to \(O(1000)\), with subsequent residuals starting at 346. The same-row run continues to \(N_{1000}\). At the far end, keep \(O(A+1)\) after the final bridge, up through \(O(A+1)+L_6\). The old seven-term endpoint was \(O(A+1)-1\).

The two seven-term representations at the exceptional transition are unique,
\[
 79=4\cdot19+3\cdot1,\qquad 80=44+6\cdot6 .
\]
Their supports are disjoint. All other steps in the stated ranges occur on the two paths. This existential choice of a path permits changing the six subsidiary rows together. Extending an arbitrary given multiset past the six-term seed and closing the global Pollock gap remain separate questions.

Run `python3 05-knowledge/results/pollock_ferrers_local_moves_20261203/oglue_check.py`. The finite path state records a row that appears in a reachable multiset. For incoming row \(s\) and outgoing row \(t\) at height \(n\), the transition requires \(n-s\) in the six-term layer if \(s=t\), or \(n-s-t\) in the five-term layer otherwise. This tracks existence of consecutive compatible choices exactly. The replay also verifies five-term coverage of the whole overshoot interval, the four greedy bounds and the endpoint arithmetic.
