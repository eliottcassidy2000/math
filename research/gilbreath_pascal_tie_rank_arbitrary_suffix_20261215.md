# Exact binary rank of terminal ties at every suffix width

Extends the [power-of-two tie-depth criterion](https://github.com/eliottcassidy2000/math/blob/5938fb27bb69a819a250624fb21959bcda52a0f5/research/nemenyi_gilbreath_pascal_rank_joint_terminal_ties_20261215.md). The input is a fixed sign chart and the depths of its supplied terminal ties. This is not a constructor for prime ties.

Let r consecutive last labels be unknown, numbered outward from the right endpoint starting at 0. At tie depth d, the coefficient of unknown j reduces modulo 2 to binom(d,j): signed subtraction becomes addition and all routes are counted by Pascal. Let M be any power of 2 at least r, and S the distinct depth residues modulo M. The binary rank R(M,r,S) is given by the following exact recurrence, not just a sufficient test.

* R(M,0,S)=0; R(1,1,S)=|S|.
* Write H=M/2, A=S∩[0,H), B=(S∩[H,M))-H.
* If r≤H, then R(M,r,S)=R(H,r,A∪B).
* If r>H, then R(M,r,S)=|A∪B|+R(H,r−H,A∩B).

Proof: modulo 2, splitting at bit H by Lucas gives rows [P_a,0] for the lower half and [P_b,Q_b] for the upper in the second case. Here P has H columns and is the full H-by-H Pascal matrix (unit lower triangular); Q is its first r−H columns. Rows with distinct residues modulo H have independent P parts. For a doubled residue, adding the two rows leaves precisely [0,Q_b]. These account for every relation among the P parts. When r≤H the high input bit is irrelevant and the rows merely merge. Induction proves the formula.

For example, with r=5 and M=8, 5 distinct depths are not sufficient: S={0,1,2,4,5} has rank 4 because its lower residues miss 3; S={0,1,2,3,4} has rank 5. More precisely when H<r<2H, full rank requires every residue modulo H, and only the paired residues (both depths j and j+H) feed the remaining rank test. One can also choose an explicit independent set of original rows: retain one representative per low residue; recursively choose paired low residues and retain their second originals. In full rank their integer tie matrix has odd determinant. Binary rank deficiency does not establish real rank deficiency.

**Transfer to nonconsecutive erasures packed in the endpoint window.** If the kept offsets are an arbitrary set of columns, the clean sum formula can fail because the lower block may no longer have every Pascal column. The exact matrix still splits into the same two Lucas halves; in particular one can first reconstruct an enveloping suffix, then restrict to any subset. The recurrence is about consecutive suffixes, including widths not powers of two. 
