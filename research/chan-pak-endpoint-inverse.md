# Reading the last root change from three integers

**PROVED.** A strong tournament with one named vertex ending just one Hamilton path has a canonical deletion. Its three path counts determine the whole last deletion, including the binary gap, and both large counts of the parent. There is precisely one kind of step in which the third count of the parent can be lost. Excluding that step after the initial triangle gives exponentially many **distinct primitive triples** at each order. Their number grows faster than the full range of possible scalar answers.

This addresses the unit-endpoint condition of [the area law](chan-pak-alternating-endpoints.md). The strong root classification is already in [Hadamard's Fibonacci count](../05-knowledge/results/hadamard_chan_pak_fibonacci_root_unique_substitute_20261211.md), by converse. The [root migration formulas](../05-knowledge/results/chanpak_bank_fusion_20261117/migration/PROOF.md) give the forward calculation. The new point is the disjoint, height-decreasing **inverse at every gap width**, extending [a three-letter decoder](../05-knowledge/results/chanpak_berggren_square_bridge_20261117/root/PROOF.md).

## The deletion and its three counts

In a parent $Q$ let $y$ have exactly one full path ending there. Use
* $h=H(Q)$,
* $k$ the count of ordered two-path decompositions with the first path ending at $y$, second path possibly empty,
* $s$ the number of full paths starting at $y$.

Start at $(1,1,1)$, the singleton. Put a transitive chain of $t$ sites before $Q$, all cross edges forward. Add the new root $c$ beating $Q$ except $y$. Let $x$ be the $t$-bit mask of chain sites beating $c$, with the first site at the **low** bit. For $t>0$ it must be even. For $t=0$ allow the step only from a nonsingleton.

For completeness, deleting $c$ from the child leaves linearly ordered strong components. Ending at $c$ requires a predecessor in the last component. Every vertex of that component can be an endpoint, by cutting a Hamilton cycle or taking the singleton. The unique ending therefore forces exactly one such predecessor $y$, itself a unique endpoint of the component. Earlier components have just one path each, hence are singletons. Strong connectivity forces $c$ to beat the first singleton if present. Conversely these conditions give both uniqueness and strong connectivity. Thus the parent and the mask are intrinsic to the rooted child.

This also identifies the scalar language with the converse of the [THM-4904 root-change grammar](../01-canon/theorems/THM-4904-root-change-word-fibers-carmichael-chamber-parity-law-sqrt-density.md). In the converse, O adds a source. Z and J add a vertex losing only to the current root, with J moving the mark. O and Z preserve a unique ending since the added vertex must come first in a path ending at the old root. J preserves it by appending the new vertex after that root. Removing any initial singleton components preserves the count and the unique ending. In the other direction create $c$ by J, then add the chain in reverse order using O for a set bit and Z otherwise. The very first J on the singleton gives the rooted edge used as the conventional seed. This concerns counts, without equating the number of grammar words with the number of rooted isomorphism classes.

Write $H,K,S$ for the new triple. The empty step gives
$$
 (H,K,S)=(h+k-s,h+k,h-s).
$$
For positive $t$, put $D=2^t$, $b=\operatorname{rev}_t(x)$ and $d=\lfloor2x/D\rfloor$. Set $P(0)=0$, $P(2a+j)=P(a)+j(a+(a\bmod2))$ for $j=0,1$. Then
$$
 H=(1+x-P(x))h+(D-b)k-ds,\qquad K=(x+1)h+Dk,\qquad S=h.       \tag{1}
$$
Indeed the word used in root migration is the $t$-bit complement of $b$, with reverse complement $x$. The one-apex path count is unchanged by reverse complement. For even $x$ it is $1+x-P(x)$ by [the binary split formula](chan-pak-remarking-23-and-seven.md#the-four-integers-to-keep).

## Disjoint inverse

All realizable triples satisfy $h\le k<2h$. For a nonsingleton also $0<2s<h$ by [THM-4876, statement 7](../01-canon/theorems/THM-4876-deletion-and-flip-increments-of-the-hamiltonian-path-count-an-increment-of-two-forces-at-most-three-paths-the-increment-ladder-thm-013-for-all-orders-and-what-extension-spectra-forbid-for-chan-pak.md). The two bounds on $k$ follow inductively. For positive gaps,
$$
 K-H=P(x)h+bk+ds,\qquad 2H-K=(1+x-2P(x))h+(D-2b)k-2ds.
$$
The second expression is positive since $P(x)=P(x/2)\le x/2$ for even $x$ by induction, $b<D/2$ and $s\le h\le k$. For an empty gap the inequalities follow at once from $s<h/2$.

For a nonsingleton target triple, test $H\le K<2H$, $H$ odd and $0<2S<H$.
1. **Empty gap iff** $0<K-H<S$. Here $K-H=s$ and $S=h-s$. In positive gaps the difference either vanishes at $x=0$ or is at least $k\ge h=S$. The empty parent is uniquely $(S+K-H,H-S,K-H)$.
2. Otherwise the parent has $h=S$. Start with $a=K-S$. While $a\ge2S$, record $j=a\bmod2$ as the next bit, low first, and replace $a$ by $(a-jS)/2$. On exit the bits give $x$, their number $t$, and $a=k$. Reject if $t=0$, $x$ odd, or $a<S$. Indeed $K-S=Dk+xS$ with $S$ odd. Every intermediate value before the $t$th halving is at least $2S$ and the final value lies in $[S,2S)$.
3. The first equation of (1) now determines $ds$. For $d=1$ it recovers $s$. For $d=0$ the recovered product must be zero and any available $s$ at $(h,k)$ works.

Always reject impossible parent bounds or failure of strict height decrease. In fact $H>h$ in every allowed step by the forward equations. Ending at $(1,1,1)$ is necessary and sufficient. The search is exact for a prescribed odd answer $H$ by trying $H\le K<2H$, $0<2S<H$, and branching at step 3 only when required. The lost coordinate really can vary. The two triples $(9,9,1)$ and $(9,9,3)$ have different start counts and both lead to $(27,27,9)$ at $(t,x)=(1,0)$.

## More primitive questions than ordinary answers

Start at $(3,3,1)$, the marked triangle. Thereafter use only empty gaps and positive gaps with $d=1$. The inverse is deterministic. The empty step has determinant one, and (1) has determinant $2^t$ for these masks. Thus every triple has gcd one by induction since $H$ is odd. At order $n$ write $a_{n-3}$ for the number of triples so obtained. There is one step of cost one and $2^{t-2}$ steps of cost $t+1$ for every $t\ge2$, with no collisions. Hence
$$
 \sum_{i\ge0}a_i z^i=\frac{1}{1-z-z^3/(1-2z)}.
$$
The growth factor is $\lambda=1+\rho=2.324717957\ldots$ where $\rho^3=\rho+1$ and $\rho>1$. This follows by the simple dominant pole, with no other pole on its circle since the available costs include one. Each step costs at most a doubling of $k$ per new vertex by (1) and the empty formula. Thus all these triples have $h\le k\le3\cdot 2^{n-3}$. A uniformly chosen triple retains at least $(n-3)\log_2(\lambda/2)-O(1)$ bits of conditional Shannon entropy given its exact answer $h$, simply by subtracting the logarithm of the scalar range.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_endpoint_inverse.py`. This [checker](../04-computation/experiments/chan_pak_endpoint_inverse.py) builds every canonical child through order nine and compares the three counts to direct path DP. The full distinct-triple counts from order three to nine are $1,3,8,21,53,136,350$. The deterministic subset gives $1,1,1,2,5,12,28$.

**OPEN.** The conditional entropy is a lower bound on ambiguity. It does not lower-bound the mass of a prescribed fiber. To obtain the prime and sevenfold targets one still needs a surviving $(K,S)$ on each corresponding height slice. The inverse discards no magnitude information, but the location of surviving slices is a separate question.
