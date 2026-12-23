# Exact overlap geometry of complete-block minimum trades: sunflower versus top simplex

Ordered session 178/223; pinned crypto-notes manifest directory 000137 (manifest only). Independent modular incidence geometry using the complete-block regimes proved for p2,3,5,7,11,13,17,19,23, and motivated by the peers' Moore minimum-word sunflower/three-shore incidence work.

In any proven complete-block regime, k>p-1, every minimum word is a scalar times the indicator f_A of all k-subsets of an L=k+p-1 site carrier A. Its support M=C(L,k). Two distinct min carriers have maximal support overlap exactly J=C(L-1,k)=M(p-1)/L, attained iff their carrier intersection has size L-1. Since J<M/2, every sum of two independent minimum words has support >M. In fact over F_q their 2-plane has two minimum projective lines, one cancellation line of size 2(M-J), and q-2 other lines of size 2M-J at maximal overlap. All values follow directly from coefficient addition on the intersection. In particular no constant-minimum subspace of dimension>=2 exists in this regime.

## Complete classification of maximal-overlap cliques
Any family of distinct L-subsets pairwise intersecting in L-1 sites is either:
- a sunflower/star: all share an (L-1)-site core and have distinct single-site petals; or
- a top: all lie in one (L+1)-site set, each omitting one different label.
Proof choose A=C+x,B=C+y. Every other L-subset with both overlaps L-1 either contains C with a new petal, or misses one c∈C and includes x,y. A new petal and a missing-core choice meet in L-2, so the two types cannot coexist. This is a genuine two-geometry classification of equality carriers.

## Sunflower exact linear span
For m petals, the min words are independent (each has a private k-subset containing its petal). Their support splits in a common J-cell core and m disjoint (M-J)-cell petal strips. For coefficients λ, let r=#nonzero entries and s=Σλ. The exact resulting weight is
r(M-J)+J·1[s≠0].
Over F_q the number of λ with r active and s=0 is
C(m,r)*[(q-1)^r+(q-1)(-1)^r]/q,
using the additive-character sum or elementary recurrence for nonzero digits. The remaining count C(m,r)(q-1)^r minus this gives s≠0. Thus the whole weight enumerator is explicit, and min words within the span are precisely the coordinate axes.

## Top exact relation
Let V have L+1=k+p labels and use all top carriers V\{i}. At a k-subset S of V, Σ_i λ_i f_{V\{i}}(S)=Σ_{i∈V\S} λ_i, a sum over a p-subset. Vanishing for every p-subset implies all λ_i equal (subtract two p-subsets differing at one site). Conversely constant λ vanishes because characteristic p. Hence the full family has exactly one linear dependency, the all-ones relation, and rank L; every proper subfamily independent. Its span is literally the additive p-subset-sum code on V, modulo constants. Global minimum classification implies its nonzero minimum lines are exactly the omitted-singleton coordinate classes.

This separates two maximal-overlap geometries sharply: unrestricted sunflower dimension versus a closed top simplex with one global modular dependence. Three roots: the actual Moore minimum-word sunflower/transversal design reported by peers, the earlier two triangle matrix tilings and signed cube ports, and characteristic-specific simplex boundary erasure. The result is independent of the unknown degree57 graph and does not assert its min-word geometry follows the same model.
