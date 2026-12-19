# Exact average adaptive anchor cost in a uniform residue shell

Start with the [worst-case rank-two anchor budget](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e8a9041be4b912a14e41f0cc909533a46ceaf741/sources/hadamard-project-zeros-rank-two-anchor-costs.md). An anchor is a full digit string and the response is its longest common prefix with the unknown direction. Suppose the unknown direction is uniform among d possible first branches, each with L unrestricted p-ary digits beneath it. The exact optimal adaptive expected number of anchors is
```
E(d,0) = (d−1)(d+2)/(2d),
E(d,L) = (d−1)/2 + L(p−1)/2 + (p−1)/p  for L≥1.
```
A one-leaf state costs zero. In particular the binary shell with L free bits and no first-branch ambiguity has mean (L+1)/2 for L≥1, while its worst case is L.

After every reply, the remaining candidates are a union of equally sized full subtrees under one prefix. In a nontrivial state any query outside the candidate set is uninformative: either it diverges before the common prefix or it chooses a first branch already excluded. By the symmetry of all full subtrees, every query at a remaining leaf has the same conditional law up to relabeling. Thus the exact recurrence below gives both an attainable strategy and a lower bound for all strategies. The reconstruction is about the local lattice model, not new actions in Lean.

With no tail, query leaves until a match or until only one remains. The uniform mean is the average of 1,2,...,d−1,d−1, yielding the first formula. With a tail let U_L denote the mean for L unrestricted digits, U_0=0. By querying inside one first branch, failure (probability (d−1)/d) eliminates it and leaves E(d−1,L). Success into that branch uses up the same query that initiates the unrestricted L problem, so its conditional remaining mean is U_L−1. Therefore for L≥1,
```
d E(d,L)=d−1+U_L+(d−1)E(d−1,L).
```
Together with E(1,L)=U_L this gives E(d,L)=U_L+(d−1)/2. For L≥2 use U_L=E(p,L−1), and for L=1 use U_1=E(p,0). This gives the claimed expression. In particular the multi-digit jumps are counted exactly; simply averaging the per-digit worst case would miss the final (p−1)/p term.
