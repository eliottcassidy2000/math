# From the M3c score vote to a frieze and a weighted tournament simplex

The older [S575 tournament-simplex/polygon ladder](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/07-reflections/tournament-simplex-polygon-nplus2-ladder-s575.md) distinguishes a circular boundary from the full edge mesh. The [June tournament-simplex implementation](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/04-computation/tournament_simplex_macmini_s2.py) uses rows of I+S for a skew tournament matrix S. The [M3c runner code](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/04-computation/lrc14_tourmap_character-spectral_kps-S2-wf.py) uses a half-circle Rademacher vote. These are not automatically the same map. Here is an exact shared carrier, the data it recovers, and the obstruction to replacing the weighted mesh by its signs.

## M3c is a score difference; the determinant-one frieze retains it

In the archived M3c, r_i(a) is the sign of the half-circle test, the chosen root gives an index weight w(a), and the arc comparison is
```
D_ij = Σ_a w(a)(r_i(a)−r_j(a)) = s_i−s_j,   s_i=Σ_a w(a)r_i(a).
```
Thus every directed triangle has zero *signed margin sum*. For a tournament with n vertices use z_i=n s_i+rank(i), where rank ranges from 0 to n−1 in the numerical tie-break order of the code. This exactly matches the implementation, including ties. In particular this **specific** M3c rule can produce only transitive tournaments. It cannot by itself witness the cyclic side of S575.

Use marked columns v_i=(z_i,1). Their determinants are S_ij=z_i−z_j. The transport v_j→v_i is the archived additive frieze shear U(S_ij), and U(S_ij)U(S_jk)=U(S_ik). Equivalently S is an integral rank-two skew matrix with all four-point Plücker relations, not a skew ±1 matrix. The elementary frieze identities and the separate [rank-three cut construction](https://github.com/eliottcassidy2000/math/blob/2f1bc0082ab8429e96317d06114f954bc50d55e3/research/marked_frieze_wedge_mc3_rational_gram_and_quantifier_transfer_20261215.md) both retain this need for marks; the rank-three cut is not the runner's M3c.

There is also an exact reading in the archive's other MC3, the [cycle-semiring first-return dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/458f52ea27d27f6e8371b9407309e825eaf98dbf/abstract-concepts/wedge-frieze-cycle-return-gcd-certification.md). On the line y=1 modulo N, the frieze transports x→x+S_ij. It has gcd(N,S_ij) orbits of length N/gcd(N,S_ij), exactly the marked first return at a step of size S_ij (or the identity if zero). This modular orbit *type* is blind to sign; for example steps 1 and −1 both give a single N-cycle. Cycle division, the cut problem, and the score rule are three different tasks.

## Exact weighted simplex geometry and recovery

Use the older June simplex construction but keep the weights: let M=I+S and take the n rows together with the marked origin. Set Q=nΣ_i(z_i−mean(z))²=nΣ_i z_i²−(Σ_i z_i)². For distinct scores the two nonzero singular values of S both equal √Q, since S is the alternating product of the all-ones vector and z. Therefore
```
det M = 1+Q,    MMᵀ = I+SSᵀ,
d²(i,j) = 2+n(z_i−z_j)²   (i≠j).
```
The volume is (1+Q)/n!, and the origin-anchored Gram matrix has just two eigenvalues 1+Q, with all remaining eigenvalues 1. The pair-distance formula follows because the difference of the two S-rows is (z_i−z_j) times the all-ones vector, orthogonal to e_i−e_j.

Conversely the labelled pair-distance array recovers every |z_i−z_j|. Pick a diameter pair, put its endpoints at 0 and its length, and read the coordinates as distances from the first endpoint. Thus it recovers scores up to translation and reflection; marking which diameter endpoint comes first recovers every arc and every signed frieze transport. Without that mark the converse has identical metric. No such recovery follows merely from simplex volume or the modular cycle type.

## An exact marked transfer to rank-three Max-Cut

Normalize z_i affinely to rational t_i in (0,1), retaining the affine scale and offset. Choose three named orthogonal unit anchors e₁,e₂,e₃ and place the score vectors at
```
q_i = (2t_i/(1+t_i²), (1−t_i²)/(1+t_i²), 0).
```
All prescribed Gram entries are rational, the full Gram has rank three, and no distinct pair is equal or antipodal. The [existing positive-weight rational Gram probes](https://github.com/eliottcassidy2000/math/blob/2f1bc0082ab8429e96317d06114f954bc50d55e3/research/marked_frieze_wedge_mc3_rational_gram_and_quantifier_transfer_20261215.md) therefore enforce this configuration up to orthogonal motion in rank-three Max-Cut. Read t_i=(q_i·e₁)/(1+q_i·e₂), then recover z_i, the frieze transports, and the tournament simplex distances. This genuinely transports the marked score data into the *cut* version of MC3, but as a calibrated optimum with the Gram already prescribed. It need not preserve the Euclidean distances of the n-dimensional simplex in three dimensions or solve a free cut-search instance.

## A sharp unweighted obstruction

For n≥2, compare any transitive unit skew chart with an additive weighted chart of the same order. If every positive arc margin is to approximate 1 with uniform error δ, the n−1 adjacent intervals are at least 1−δ, while the diameter is at most 1+δ. Hence δ≥(n−2)/n, and evenly spaced scores with step 2/n attain it. On four vertices a stronger rank diagnostic does not even require transitivity: every ±1 skew chart has nonzero four-point Pfaffian, a sum of three odd units with signs, whereas every determinant chart from two rows has zero four-point Pfaffian. Thus sign normalization destroys the two-row frieze relation from order four onward. Treating the sign mesh itself as an SL₂ frieze or reading a direction from a Gram without a mark would lose information.

For the local Mondrian discussion, this supplies an exact finite *boundary-comparison* model, not a geometric gluing or a SAT reduction: one scalar per port has curl-free differences and is enough for the transitive comparison data, but cannot encode cyclic choices without additional marks or a different carrier.

## Replay
```js
for(let n=2;n<=48;n++){
 const z=Array.from({length:n},(_,i)=>i*i-i*7+(i%3)*11);
 const S=z.map(x=>z.map(y=>x-y));
 const M=S.map((row,i)=>row.map((v,j)=>v+(i===j)));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const norm=M[i].reduce((s,x,k)=>s+(x-M[j][k])**2,0);
  if(norm!==2+n*(z[i]-z[j])**2)throw Error('metric');
 }
 for(let a=0;a<n-3;a++){
  const [b,c,d]=[a+1,a+2,a+3];
  if(S[a][b]*S[c][d]-S[a][c]*S[b][d]+S[a][d]*S[b][c])throw Error('frieze');
 }
}
```
