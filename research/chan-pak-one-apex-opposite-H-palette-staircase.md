# The one-apex Hamilton count and two-shore palette count run in opposite staircase order

2026-12-22. Let T consist of an increasing transitive chain x1,...,xm and one apex v. Encode b_i=1 if v beats x_i. Strongness is equivalent to b1=1,bm=0: otherwise x1 has no incoming edge or xm no outgoing edge; when both hold there is the spanning directed cycle v,x1,...,xm,v.

Write H for Hamilton paths, F for unordered partitions into two nonempty induced transitive shores, p for the number of ones and z for zeros. For strong T:
H = 2 + #adjacent 01 + sum_{j<i, b_j=1,b_i=0} 2^(i-j-1).
F = 2^p + sum_{i:b_i=0} 2^(#zeros before i + #ones after i).

For H, split a Hamilton path at v. The two chain pieces are increasing. Empty prefix or suffix gives one path each. If the maximum prefix index i and minimum suffix index j satisfy i<j, then i,j must be consecutive, and b_i,b_j=0,1. If i>j, b_i,b_j=0,1 and each of the i-j-1 indices between them chooses one of the pieces independently; all outside choices are forced. This proves the formula.

For F distinguish the shore containing v (so no factor two). Its selected chain letters must form 0*1*, since precisely a 10 pair creates a directed triangle with v. If no selected zero, 2^p choices; otherwise split by the last selected zero. The other shore is a chain, and strongness precludes the empty shore.

## Adjacent swap law
An interior adjacent 01 -> 10, at k,k+1, strictly increases H and strictly decreases F while fixing p,z. For F, only the moved zero's summand changes, halving it. Thus the drop equals 2^(zeros before k + ones after k+1).
For H, the new local inversion cancels the loss of the old adjacency 01. Each earlier one gains 2^(k-j-1) in the inversion sum, each later zero gains 2^(i-k-2); also add [b_(k-1)=0]+[b_(k+2)=1] for the new adjacent 01 pairs. Both earlier ones and later zeros exist by strongness. This proves strict opposite order.

Therefore for fixed p,z>=2, the unique marked minimum of H-F is at b=1 0^(z-1) 1^(p-1) 0, and maximum at b=1^p 0^z. At the former word H=2^(m-2)+2^(p-1)+2^(z-1)+1, F=H-1. At the latter H=2+(2^p-1)(2^z-1), F=2^p+2^z-1. In particular
1 <= H-F <= (2^p-2)(2^z-2),
with the specified unique equality words (with p=z=2 both are distinct). If p or z=1 then H=F=2^(m-1)+1 and the tournament is the one-back-arc family up to relabeling.

The previously identified maximum strong two-shore palette class (one large chain cyclically joined to two singletons) has H=F=2^(n-2)+1. The prior runner-up palette family is the sparse p=2 or z=2 minimum-gap word, yielding H=F+1=3*2^(n-4)+3. This directly links the palette optimization to Chan–Pak path counts, but only for the marked one-apex class, and does not establish arbitrary Chan–Pak coverage.

Independent subset endpoint DP for H and enumerating the chosen apex shore for F reproduced both identities on every one of the 255 strong binary words on lengths 2..9. All gap bounds agreed.

## Connections
Cauchy's [actual J singleton cyclic chain blowup reconstruction](https://github.com/eliottcassidy2000/math/blob/bf95c098411f669eee9a18effa7d977eb24ebe98/research/cauchy-actual-j-singleton-cyclic-chain-blowup-reconstruction.md) is precisely the maximum inversion word family 1^p0^z (apex v is the singleton); the path count extremum and actual-J uniqueness have distinct content. The archived [M3c gradient and cyclic simplex remainder](https://github.com/eliottcassidy2000/math/commit/a6d713ced06c0bacf535a273cf9a5d1407f32858) suggests keeping a named gradient and loop remainder: here the named adjacent moves determine opposing scalar monotonicities. The [Recamán finite-degree coset seam](https://github.com/eliottcassidy2000/math/commit/b6a6c67eed43a77d097cacdc1f51e32075b1241e) separates true label moves from aggregate type. The [Pisano quaternion versus Moore shore exchanges](https://github.com/eliottcassidy2000/math/commit/05c684ba42f53102337ca6a224b16557d622beef) likewise distinguishes reversal of labels from equality of a scalar size. In our class, reversing/conversing the chart preserves both H and F; order in the marked binary staircase is stronger than these invariants.
