# How much of an order does a Hamilton count carry?

This is the quantitative companion to the [primitive-triple selectors](SELECTORS.md). The three denominators matter: unlabelled classes, uniformly labelled tournaments, and uniformly path-marked objects. The last means fix a Hamiltonian ordering of the labels and uniformly orient the other arcs, as in the tiling model.


There is also a proportion *inside a given tournament*: \(H(T)/n!\) is the chance a uniform vertex ordering is a directed path. This is a literal rational period in the language of the attached Ayoub article: the orderings cut \([0,1]^n\) into open rational simplices of volume \(1/n!\); integrate \(1\) over the union indexed by directed paths, ignoring measure-zero boundaries. For an ordinal join of sizes \(m,n\), this volume is the product of the two inner proportions divided by \(\binom{m+n}{m}\). The divisor is the interleaving choice lost when the first component must entirely precede the second. Thus “counts multiply” and “volume fractions multiply” are not the same statement. Individual ordering fractions tend to zero even for the extremal tournament, by [Alon's upper bound](https://web.math.princeton.edu/~nalon/PDFS/hamilton1.pdf) \(H(T)/n!\ll n^{3/2}2^{1-n}\). This inner volume is also different from the count-fibre probabilities below.

## 1. The three exact generating functions at fixed count

For \(q>1\), let \(\mathcal S_q\) be the finite set of strong isomorphism classes with exactly \(q\) Hamilton paths. Finiteness follows from [Busch's lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3). Define
\[
 b_q(z)=\sum_{C\in\mathcal S_q}z^{|C|},\qquad
 a_q(z)=\sum_{C\in\mathcal S_q}\frac{z^{|C|}}{|\operatorname{Aut}C|}.
\]
Every tournament decomposes uniquely into a linearly ordered sequence of strong components. Its Hamilton count is the product, and its automorphism size is the product, since components cannot be interchanged. If \(f_q=a_q\) or \(b_q\), then
\[
 G_h(z)=\sum_{r\ge0}\frac{1}{(1-z)^{r+1}}
 \sum_{\substack{q_1,\ldots,q_r>1\\q_1\cdots q_r=h}}\prod_i f_{q_i}(z).
 \tag{1}
\]
There are \(r+1\) singleton gaps, including the two ends. The empty list contributes only at \(h=1\). Since \(q_i\ge3\), the numerator data are finite at fixed \(h\). This gives an eventual polynomial in \(n\) with degree the largest realizable \(r\), and positive leading term if \(h\) occurs.

Let \(B_n(h)\) or \(A_n(h)\) be the coefficient with \(f=b\) or \(a\). The three probabilities at order \(n\ge1\) are
\[
 \frac{B_n(h)}{\#\{\text{isomorphism classes at }n\}},\qquad
 \frac{n!\,A_n(h)}{2^{\binom n2}},\qquad
 \frac{h\,A_n(h)}{2^{\binom{n-1}2}} .
\]
For the last formula, an automorphism fixes no individual Hamilton ordering unless it is identity, so a class with \(h\) paths has \(h/|\operatorname{Aut}|\) path-framed tilings. Equivalently choose a uniformly labelled tournament with probability proportional to its \(H\), then a path uniformly in it. These are exact, not approximations by the typical class size.

In particular **one preferred witness per count cannot represent a nonnegligible share of the path mass**, even if it covers every admissible count. In order \(n\) there are at most \(n!\) possible heights, each class has at most \(n!\) paths, and such a selector occupies fraction at most \((n!)^2/2^{\binom{n-1}2}\). Even retaining all primitive triangles with hypotenuse at most \(n!\) as separate choices, while using only one tournament per triangle, leaves the same asymptotic bound up to a constant: there are \(O(n!)\) pairs of positive Euclidean parameters with \(m^2+n^2\le n!\). Existence and mass are radically different scales.

## 2. The dominant component carrying the sevenfold partner

Suppose \(h=\prod p^{e_p}\) uses only realized odd prime counts \(p\ne7\), each with a realized \(7p\) partner; in particular this applies to the earlier Gaussian atlas on \(5,13,113\). Let \(E=\sum_p e_p\). A leading-order SCC list at \(h\) has \(E\) nontrivial components, all at prime counts: no factor can occupy more than one prime factor per component. At \(7h\), count 7 is unavailable, so again a list has at most \(E\) components; all \(E\)-component lists have exactly one \(7p\) component and the other factors are prime. For \(F_p=f_p(1)\), the two leading terms from (1) are
\[
 [z^n]G_h(z)\sim n^E\prod_p\frac{F_p^{e_p}}{e_p!},\qquad
 \frac{[z^n]G_{7h}(z)}{[z^n]G_h(z)}
 \ \longrightarrow\sum_p e_p\frac{F_{7p}}{F_p}.
\]
The ordering multinomial cancels the gap factor \(1/E!\). Thus, among the dominant lists with count \(7h\), the chance that \(p\) is the carrier of 7 is proportional to \(e_pF_{7p}/F_p\). Taking \(f=b\) gives uniform unlabelled classes; taking \(f=a\) gives either uniform labelled or uniform path-gauged within that fixed target, since the factor \(7h\) is then constant. Comparing the two targets in the **global path-framed law**, the odds ratio is seven times its labelled-law analogue.

For a concrete check, the atlas has one rigid strong core of count 5 (order 4), and two rigid strong cores of count 35 (both order 7), exhausted by the Busch cutoffs. Thus \(B_n(5)=A_n(5)=n-3\) for \(n\ge4\), and \(B_n(35)=A_n(35)=2(n-6)\) for \(n\ge7\). In the path-framed law the ratio of their total masses tends to **14**, not 7 or 2. More generally for \(h=5^e\) the limiting ratio for \(7h\) versus \(h\) is \(14e\), even if other smaller-component-count lists contribute at finite order.


The independent [atlas replay](replay.js) also finds one rigid count-13 core at order 5, and 29 rigid count-91 cores (15, 12, 2 at orders 7, 8, 9). Thus for \(h=5^a13^b\), the limiting path-framed mass ratio \(7h:h\) is \(14a+203b\). Given \(H=7h\), the probability that a \(13\)-component carries the factor 7 tends to \(29b/(2a+29b)\). The two norm generators are not interchangeable choices.

### The literal case 57: the shortest triangle becomes dominant only later

The only two coprime leg factorizations are \(1\cdot57\) and \(3\cdot19\), giving \((57,1624,1625)\) and \((57,176,185)\). In this special fibre they are also the two possible nontrivial-component patterns; both orders of \(3,19\) count separately. The numerator inventories verified in the replay give the weighted (labelled divided by \(n!\)) series
\[
 G_{57}(z)=\frac{(8/3)z^7+3z^8}{(1-z)^2}+\frac{(4/3)z^9}{(1-z)^3},
 \qquad G_{29}(z)=\frac{4z^6+2z^7}{(1-z)^2}.
\]
In the unlabelled series replace \((8/3)z^7+3z^8\) by \(4z^7+3z^8\) and \((4/3)z^9\) by \(4z^9\). The count-29 series is the same in both models. Thus 57 is asymptotically \(n/9\) times as prevalent as 29 among labelled boards, \(n/3\) among unlabelled classes, and carries \(19n/87\) times the **path-framed** mass. The one-core pattern appears first, but its fraction conditional on count 57 tends to zero; the two-core pattern first appears at order nine and eventually supplies almost every board in the fibre. In this case the geometrically shortest triangle selects the eventual majority, not the first witness.

## 3. Globally, path bias has a different limit

Let \(H\) be the count of a uniform labelled tournament and \(\mu_n=n!/2^{n-1}\). The previous fixed-fibre ratio does not mean the whole path-framed and labelled distributions diverge. In fact the two distributions of \(H\) have total variation distance
\[
                \operatorname{TV}\sim\frac{1}{\sqrt{\pi n}}.
 \tag{2}
\]
Here is a direct proof, and an exact low-degree explanation. Normal asymptotics for Hamiltonian counts in random tournaments go back to [Janson's random-tournament work](https://doi.org/10.1002/rsa.3240060209); the proof below also gives the explicit bias constant.

Expand \(H/\mu_n\) in the orthogonal monomials of the independent signed edge variables. For a fixed ordering, its Hamilton event contributes a product of \(1\) plus one signed variable on each consecutive pair. A set of edges occurs only if it is a linear forest. Contract its paths to blocks; reversing any odd-edge block cancels its coefficient. Therefore for a forest of \(k>0\) edges in \(c\) positive components, each of even length, its coefficient has magnitude \(2^c(n-k)!/n!\). There are
\[
 \frac{n!}{2^c c!(n-k-c)!}\binom{k/2-1}{c-1}
\]
such forests: choose the composition of \(k/2\), fill ordered blocks with distinct vertices, divide by their reversals and ordering. Parseval gives their total squared coefficient by multiplying these two formulas (the coefficient is squared). The first part, \(k=2,c=1\), is exactly \(2(n-2)/(n(n-1))\). The tail \(k\ge4\) is \(O(n^{-2})\): use \((n)_k\ge(n/e)^k\), from the average of \(\log j\), and \((n-k)!/(n-k-c)!\le n^c\) with \(c\le k/2\); all remaining factors grow at most exponentially in \(k\), so sum the geometric upper bound. In particular
\[
 H/\mu_n=1+\frac{8(C_3-\mathbb EC_3)}{n(n-1)}+R_n,\qquad
 \mathbb E R_n^2=O(n^{-2}).
\]
To identify the quadratic term, let \(S_v=\sum_{w\ne v}X_{vw}\), with \(X_{wv}=-X_{vw}\). Its signed wedge sum is \(U=-\tfrac12\sum_v(S_v^2-(n-1))=4(C_3-\mathbb EC_3)\); the latter equality follows by subtracting the number of transitive triples \(\sum_v\binom{(n-1+S_v)/2}{2}\). The first bias is therefore a directed-triangle effect, not a selector for an individual integer.

For completeness, \(U\) is asymptotically normal divided by \(\sqrt{M}\), \(M=n\binom{n-1}{2}\) by orthogonality. Replace the independent signs one by one by standard Gaussians. For a fixed variable, \(U/\sqrt M=B+X_eD\) with \(B,D\) independent of that input and \(\mathbb E|D|^3=O(n^{-3})\): at most \(2(n-2)\) coefficients of magnitude \(1/\sqrt M\) appear in \(D\), and the fourth moment gives this estimate for mixed sign/Gaussian inputs. Taylor expansion for smooth tests with bounded third derivative cancels the first two moments, so the total replacement error is \(O(n^{-1})\). For Gaussian variables, diagonalization reduces to a sum of independent centered multiples of \(\chi_1^2\). The off-diagonal matrix has at most \(2(n-2)\) entries of magnitude \(1/2\) in each row, so its operator norm is \(O(n)\), while its Frobenius norm is of order \(n^{3/2}\). The maximum normalized coefficient tends to zero and the Lyapunov bound follows. The remainder estimate above then gives \(\sqrt{n/2}(H/\mu_n-1)\Rightarrow N(0,1)\) with bounded second moment. Consequently its first absolute moment tends to \(\sqrt{2/\pi}\). Since the path law has likelihood ratio \(H/\mu_n\), a function of \(H\) alone, its total variation distance equals \(\tfrac12\mathbb E|H/\mu_n-1|\) even after projecting to counts. This proves (2).


The same leading constant holds against the law of a uniformly chosen **unlabelled class**. For a quick bound, only permutations with all cycles odd can preserve a tournament (the halfway power of an even cycle reverses a pair). For such a nonidentity permutation moving \(m\) sites, every unordered pair involving a moved site belongs to an orbit of length at least three: the induced order is odd, and a fixed pair would require both vertices fixed. The number of independent orientations lost is at least
\[
 \tfrac23\{m(n-m)+\tbinom m2\}\ge m(n-1)/3 .
\]
So the uniformly labelled law satisfies \(\mathbb E(|\operatorname{Aut}|-1)\le\sum_{m=3}^n n^m2^{-m(n-1)/3}=O(n^3\,2^{-(n-1)})\) as \(n\to\infty\). Uniform unlabelled sampling (then giving uniform labels within the selected class) has likelihood ratio \(|\operatorname{Aut}|/\mathbb E|\operatorname{Aut}|\) to the labelled law. Their total variation distance is therefore exponentially small, also after projecting to the count. Use the triangle inequality with (2). The measures are globally close while the relative masses of two particular far-tail fibres can be quite different.

The global result neither gives a pointwise local limit for any particular count nor says how much mass falls in a prescribed rare arithmetic family of counts. The fixed-fibre analysis is exactly where those counts should be compared instead.
