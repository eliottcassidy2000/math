# Pruned Rule30 graphic torsion: first odd primes are literally 3,5,7 (139)

Manifest only: 000139-p-needs-superlinear-circuits, tree 6386c1a304338081cf9ab2f80ea7131d7f02ff5c. Independent public graph arithmetic, not a complexity theorem. [138](https://github.com/eliottcassidy2000/math/commit/f1899965cff662aaad74ebc5f310c9c0f714c47f) gave the entire 2-primary Smith tower for full Rule30 quotient topologies. On a pruned layer, one-pair and two-pair edge replacements differ. This creates literal odd torsion for the first time.

## General odd-prime reduction
From [124](https://github.com/eliottcassidy2000/math/commit/00d25e356984f55c724bbbdd9cab177c8c9d814f), the new graph is obtained by subdividing precisely the lower edges whose grandparent has two complete pairs, then doubling every edge. For any odd p, eliminate the newly inserted vertices from its reduced integer Laplacian: they have diagonal 4, a unit in Z_p, and off-diagonal -2 to their respective endpoints. The Schur complement is the lower graph's weighted Laplacian with weight two for un-subdivided edges and one for subdivided edges (an original loop gives zero net contribution). Thus all nontrivial p-primary Smith factors exactly equal those of this weighted lower graph. The inserted-vertex pivots contribute only units at odd p. This is an actual local coordinate comparison over Z_p, not a statement that arbitrary repeated eliminations have unit pivots once nonsimple weights appear.

## First mixed microcosm, complete integral answer
Take the first nontrivial full-layer graph: four parallel edges between two vertices. On the next layer retain one complete pair over a of its lower edge labels, two pairs over b, with a+b=4. This is realized by an actual named prefix mask. Before final parallel doubling the graph consists of a direct edges and b two-edge paths joining the same endpoints. More generally let a,b>=0, a+b>=2. Reduced Laplacian of the undoubled graph (root at one endpoint) is
 [ a+b   -1 ... -1 ]
 [ -1      2 I_b  ].
If b=0 its group is C_a. If b=1 it is C_(2a+1), plus one trivial invariant. For b>=2 its full reduced Smith list is 1,1, 2 repeated b-2 times, 2(2a+b). Proof: with generators v and e_i the relations are 2e_i=v and (a+b)v=sum e_i. Put z=e_1, v=2z and y_i=e_i-z. Then 2y_i=0 and (2a+b)z=sum_(i>=2)y_i. Eliminate y_b, giving remaining relations 2y_i=0 for i=2,...,b-1 and 2(2a+b)z=0. Two unit Smith slots account for the eliminated generators. The final doubling scales EVERY reduced Laplacian Smith factor by two.

Thus full critical group after that operation:
- b=0: C_(2a);
- b=1: C2 × C_(2(2a+1));
- b>=2: C2² × C4^(b-2) × C_(4(2a+b)).

At a+b=4, the exact table is
 (a,b)=(4,0): C8
 (3,1): C2 × C14 (odd prime 7)
 (2,2): C2² × C24 (odd prime 3)
 (1,3): C2² × C4 × C20 (odd prime 5)
 (0,4): C2² × C4² × C16 (pure dyadic).
No other odd prime can occur in this four-edge microcosm. The mixed effective conductance determinant is 2a+b=4+a. Thus the familiar {2,3,5,7} family appears as the exact dyadic/subdivided seam arithmetic, not as a guessed relation to prime distribution. Pure full symmetry loses all odd torsion; breaking it in precisely the mixed directions creates the three named prime options.

## Replay
```python
import sympy as s
from sympy.matrices.normalforms import smith_normal_form
for b in range(5):
 a=4-b;L=s.zeros(b+1);L[0,0]=2*(a+b)
 for i in range(1,b+1):L[0,i]=L[i,0]=-2;L[i,i]=4
 S=smith_normal_form(L,domain=s.ZZ)
 d=sorted(abs(int(S[i,i])) for i in range(b+1))
 expected=[2*a] if b==0 else [2,2*(2*a+1)] if b==1 else sorted([2,2]+[4]*(b-2)+[4*(2*a+b)])
 assert d==expected
 print(a,b,d)
```

Archive roots: [twin sandwich coherent Pascal deletion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-twin-sandwich-pascal-deletion-tower.md) retains forbidden offset marks; [divisor staircase Zeckendorf packing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/divisor-staircase-zeckendorf-packing-and-twin-sandwich-mark.md) gives the separate 2,4,8→2,3,5 packing pattern and stresses missing odd residues; [punctured Ferrers rank twin rail](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/punctured-divisor-ferrers-rank-and-twin-sandwich-rail.md) keeps the flanking 5,7 names rather than the rank alone. The present exact Smith computation is a new microcosm with the same numbers, not a proof that twin-prime sandwiches explain torsion in general. The distinction between local good-reduction unit pivots and global odd Smith heights matches the seminar's absolute shtuka comparison problem in a concrete finite graph. No general proof about Fermat primes, Chan–Pak or Collatz.
