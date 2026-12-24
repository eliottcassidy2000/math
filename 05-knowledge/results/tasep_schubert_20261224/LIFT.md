# How one more marked position passes through a cut

This is the local lemma for [2 insertion](INSERT.md). All positions are one-based. A cut $k$ is the [full elementary Pieri step](DIAMOND.md#allowed-steps). A deletion $\Psi_q$ uses cut $q-1$, requires the entry at $q$ to become 1, then erases it and decreases all other values by one.

## The merge

A state consists of $w\in S_N$, an insertion site $1\le j\le N+1$, a list $P=(p_1<\cdots<p_d)$ of positions at least $j$ and an integer $t\ge j-1$. Each $p_i$ is a **record in the suffix starting at $j$**. Thus $w_{p_i}$ exceeds all entries in positions $j,\ldots,p_i-1$. Write
$$
 \alpha_i=w_{p_i},\qquad
 h=\#\{i:\alpha_i\le t+i\},\qquad G=t+h+1.
$$
The counted indices form an initial segment. Impose just the following bound on the prefix.
$$
 \max_{i<j}w_i<G.                                                   \tag{1}
$$
The empty maximum is 0. Define $M(w,P,j,t)$ by inserting a position at $j$, shifting the first $h$ listed values one listed site earlier, starting with the new site, and putting $G$ at the last vacated site. For $h=0$ put $G$ at $j$. All other old values $x$ become $f_G(x)=x+\mathbf1_{x\ge G}$. Allow fixed-point padding. Equivalently, merge $t$ into the weakly increasing list $\alpha_i-i$ and add back the new indices, keeping the other values in the same relative order. In this description $t$ counts unlisted values, including positions before $j$. This proves injectivity for fixed $P,j,t$ by removing one occurrence of $t$.

By (1), every prefix value stays fixed. The multiset to its right is enlarged by one value greater than the entire prefix. Within the suffix the new list consists of records. Indeed if a value moves earlier it exceeded all the intervening suffix entries, and the value at the last vacated site increases. The length increases by
$$
 \ell(M)-\ell(w)=t+1-j.                                           \tag{2}
$$
To prove (2), first insert $G$ at $j$ and increase all old values at least $G$ by one. By (1) all $j-1$ earlier values are smaller, so the length gain is $G-j$. Now move $G$ successively through the first $h$ listed sites by exchanging it with $\alpha_1,\ldots,\alpha_h$. Each swap is a downward cover. Its intervening sites are in the suffix and all have values below the incoming record $\alpha_i$. The net gain is $G-j-h=t+1-j$. This argument only uses suffix records. A prefix value can exceed one of those records, so subtracting all unlisted predecessors from its global rank would give an incorrect individual inversion count.

## A cut at or beyond the insertion

Take a cut $k\ge j-1$ taking $w$ to $u$. Remove the first member of $P$ strictly beyond $k$, if any, obtaining $P'$. Use parameters $(u,P',j,t+1)$ at the output. Then the following statements hold.

1. The surviving marks are records of the new suffix.
2. If the output satisfies (1), so does the input.
3. Under this bound, cut $k+1$ takes $M(w,P,j,t)$ to $M(u,P',j,t+1)$.

This includes deletion at $q\ge j$ with $q\notin P$ by setting $k=q-1$. Putting back the deleted 1 at $q$ raises every listed value by one, so the criterion for shifting a listed value is unchanged between parameters $t$ after deletion and $t+1$ before erasure. The merge leaves the 1 at $q+1$. Thus the lifted deletion is at $q+1$, the surviving positions are renumbered, and $t$ is unchanged across deletion.


### Interlacing and the prefix bound

For a record at $p\in P$ and every $j\le i<p$ on the left of the cut, we have
$$
 u_i\le w_p.                                                       \tag{3}
$$
Take the covers with larger exchanged values strictly decreasing, available by [Bergeron–Sottile, (4.2.1)](https://arxiv.org/pdf/alg-geom/9703001#page=23). For a right record, targets on the right before $p$ were originally below $w_p$ and can only decrease. Until $w_p$ is exchanged it blocks any larger target beyond $p$. Once it is exchanged all subsequent targets are smaller. This proves (3) for right records.

At the swap of the left record $y=w_p$ with $Y>y$ at right position $z$, all positions from $j$ to $p-1$ have values below $y$ because $p$ blocked them. No position in $[p+1,z)$ holds a value strictly between $y,Y$. Until $y$ at $z$ is taken again, no earlier suffix site can rise above $y$ by reaching beyond $z$. Nor can any value in $(y,Y)$ appear in the right part before $z$. To enter it would require a swap with a still larger value there, necessarily below $Y$ by the chosen order. After $y$ is taken all subsequent targets are smaller. This proves (3) for left records too.

Let $m$ be the number of listed positions at most $k$. Write $\beta_i=u_{p_i}$ for $i\le m$. With $c=\alpha_{m+1}$ if present, otherwise $\infty$, we now have
$$
 \alpha_i<\beta_i\le\alpha_{i+1}\quad (1\le i\le m),
$$
using $c$ as the last upper bound. Left records therefore survive. All ascents within the right side survive a cover, since a right value cannot drop past a smaller intervening one. Furthermore the final value at any later right record is still strictly above $c$. Any exchange targeting a value above $c$ happens before the first exchange of $c$, and is blocked by that slot if the incoming value is below $c$. Thus all later right records remain suffix records. Only the first right mark is dropped from the list.

Let $l$ be the number of shifted marks at the output. Then $l\le h$ under the output bound, with strict inequality if $l>m$. For $l=0$ this is immediate. If $1\le l\le m$, then $\alpha_l<\beta_l\le t+1+l$ makes $l$ eligible at input. If $l>m$ and $h\le l$, the last shifted output mark was originally number $l+1$, with value $>t+1+l$. This value must have passed to a left site, necessarily before $j$ by (3) applied to $c$. It would violate the output bound. Each prefix position strictly increases, so $\max_{i<j}w_i\le t+l\le t+h$ as required.

### Splicing one arrow into the cut

A left site changing from $x$ to $y>x$ contributes an arrow $y\to x$. Each right site records a decreasing chain of these arrows from its initial to its final value, possibly empty. Conversely, if all arrows can be partitioned into such chains, perform the swaps down each chain, using the indicated left site once per arrow. These are upward swaps. If the length gain equals the number of arrows, each swap is a cover since each increases length by at least one. By (2) the augmented cut has length gain exactly $k+1$.

**Case 1.** Suppose $h>m$, so $c\le t+m+1$. Then $l=h-1$. Indeed all $m$ left marks shift at the output by $\beta_m\le c$ when $m>0$. Each shifted right mark after $c$ still qualifies because its value weakly decreased and now its index is one smaller while the threshold is one larger. The converse bound was proved above. The two gaps are therefore equal to $G$.

The old $m$ marked left arrows move one marked site earlier. Their values are unchanged. The last augmented left mark starts at $c$ and ends at a value $d>c$. If $h=m+1$ then $d=G$. Otherwise $d$ is the final value at the second right mark. All right chains originally starting at or above $G$ are empty, since taking such a target is impossible both for the suffix by (3) and for the prefix by (1) at output. Relabel these empty chains by $f_G$.

For the other right chains, move those of shifted marks after $c$ one marked site earlier. At the old right site of $c$, this gives a chain ending at $d$ (the empty chain at $G$ if $h=m+1$). Append $d\to c$ and the old chain from $c$. If a shifted right site at the end of the list receives $G$ at both input and output, use its empty chain. All other chains stay in place. These are precisely the required right endpoints, including when $m=0$.

**Case 2.** Suppose $h\le m$. The inequalities $\alpha_i<\beta_i\le\alpha_{i+1}$ imply $h-1\le l\le h$. No right mark shifts.

* If $l=h-1$, both gaps are $G$ and $\alpha_h<G\le\beta_h$. Apply $f_G$ to every old chain, inserting $G$ into the arrow $f_G(\beta_h)\to f_G(\alpha_h)$. The first $h-1$ marked arrows shift one site earlier, the $h$th splits into two and the remaining arrows simply have their values relabelled. The right endpoints are both relabelled by $f_G$ as required.
* If $l=h$, the input gap is $G$ and the output gap is $G+1$. All old arrows $y\to x$ become $f_{G+1}(y)\to f_G(x)$, with the first $h$ marked arrows shifted one site earlier. They still decrease since $x<y$. The extra arrow is $G+1\to G$. Insert it at the occurrence of $G$ in the old chains, padding if necessary. Every value occurs exactly once as a vertex of those chains, either at a right start or as a left input. At this vertex the incoming value is now $f_G(G)=G+1$ and the outgoing one $f_{G+1}(G)=G$, with the same prescription at a right endpoint. The extra arrow joins them. At every other vertex the two relabellings agree.

This proves the cut assertion in all cases.


## A deletion before the insertion

Let $q<j$. The new parameters after $\Psi_q$ are $j-1,t-1$, and the same list of positions decremented by one. Assume the output satisfies (1). Then the input satisfies (1), the shifted count stays the same, and the merged states are joined by $\Psi_q$.

Indeed take $u$ just before removing 1. Relative to $u$ the threshold is still $t$, since removal will decrease all listed values by one. Ascents in the right part survive as above. With $l$ shifted marks at output, every value before $j$ in $u$ is at most $t+l$, including the 1 at $q$. The shifted count can only increase, since right values weakly decrease. If $l>h$, the old $l$th mark held a value above $t+l$ and had to give it to a left site, impossible. Thus $l=h$. Every old value before $j$ either stayed there or was taken by a left site, proving (1) at input.

Both merges before erasure now use the same gap $G$. Every exchange is below $G$, since every left site ends below it. Apply the same arrows, moving right chains along with their listed sites and adding the empty chain at $G$. Each left position remains the same. Equation (2) ensures these are covers. The 1 at $q$ is still there. Erasing it gives the stated output.

We will also use the version with just a cut $k<j$, no erasure, when the merge shifts **all** listed sites and inserts a new largest value beyond the support. Use the same list and parameters after this cut. If the whole chain stays below the gap, the same right-chain argument lifts the cut. The suffix record condition persists since ascents among right positions survive.
