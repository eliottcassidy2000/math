# Anchor-locality trade for binary-shore recovery with one silent lie

If a deterministic distinct-span protocol uses at most n+k queries to recover n>=3 binary shores with an anchored zero and one arbitrary incorrect difference, then

    n <= 2^(k+1) - k - 4.

In particular the earlier logarithmic lower bound improves by at least one read: Q(n)>=n+ceil(log2(n+4))-1. Combine with the independent Q(n)>=n+3 bound at small n.

## Proof

Use [Kaczynski's bridge-repair accounting](https://github.com/eliottcassidy2000/math/blob/4770579a7aa149301bc7a14ee6a51a7a0f1348f0/research/gilbreath-binary-shore-one-lie-sharp-overhead.md): on the all-zero transcript there are n component joins and z closing edges. Its terminal graph is connected with no bridges. Write p_j for the number of bridges first repaired by closing edge j, so sum p_j=n.

Reveal a nonzero answer instead at closing edge j when p_j>0. If the old component contains the anchor, at least ceil(p_j/2) repaired bridge cuts on one side of the anchor yield a nested family of cut indicators of the same sign. If the old component excludes the anchor, use the same endpoint side for all p_j cuts; the full set is nested. Each cut tape spent the lie on its own bridge. In both cases also include the all-zero tape on this component, with the lie spent on closing edge j. That tape is nested with the others. All other old components may carry independent constants unless they contain the anchor.

After the reveal, a query involving a free component is answered zero and merges it with the other queried component; it does not reduce the nested family. If a free component is absorbed by a pinned component it copies one threshold of the nested family. Queries only in pinned components have at most two actual responses because differences between two common-direction binary thresholds take at most two values. Thus the free merges and the binary candidate splits consume disjoint reads, with legal truthful answers for every candidate retained after the reveal.

If the graph immediately after the reveal has c components, the reveal occurs at query n+1-c+j. In the anchored case there are c-1 free merges and at least ceil(log2(1+ceil(p_j/2))) split reads, hence p_j <= 2^(k-j+1)-2. In the unanchored case there are c-2 free merges and at least ceil(log2(1+p_j)) split reads, hence p_j <= 2^(k-j+1)-1.

The last closing edge is in the anchor component: any subsequent component join would create a bridge that no later edge can repair. Moreover z<=k-1. To see this, assume z=k. The last edge is then the last available query and must repair at least one bridge, since otherwise the all-zero graph became bridgeless earlier; we may normalize the protocol to stop on that transcript as soon as this occurs. A changed closing report leaves at least the zero tape and one bridge tape. Both are consistent, so a further query is needed. This contradicts the budget.

For j<=z the bounds also hold if p_j=0. Sum the unanchored bound over j<=z, subtract one for the final anchored edge, and use z<=k-1:

    n <= sum_(j=1)^z (2^(k-j+1)-1) - 1
      <= sum_(j=1)^(k-1) (2^(k-j+1)-1) - 1
       = 2^(k+1)-k-4.

The argument is solely about binary interval report recovery, not prime realization.
