# Conditional Petersen seams and the three marked divisor leaves

[The nine-clock seam law](https://github.com/eliottcassidy2000/math/blob/b4d85904c04a86c0383df564c07480efe31b8291/research/paley-nine-petersen-seam-and-vertex-degree-laws.md) gives the crossing count X_s at one symbol of KG(6,2) for a uniformly chosen minimal marked repair (uniform spanning tree). Condition on the Petersen deletion at symbol s staying connected, i.e. X_s=5. The Petersen tree is uniform and the five outside duads through s attach as independent uniform leaves. Under this conditioning:

* For any other symbol t, **X_t = 7 + Bin(3,2/5) + Bin(4,1/2)** in distribution, with independent terms. Its Petersen part has at least three components; in particular no two distinct deletions can stay connected.
* Each pair of the five remaining seam counts has covariance **−43/100**, conditional on X_s=5. The two independent binomials within one count do not imply independence across the seams.
* Give the ten Petersen vertices the old [p²qr divisor labels](https://github.com/eliottcassidy2000/math/blob/13c0a810fc470787db7a1ed27445fbe78da095bd/05-knowledge/results/four_against_one_cubic_aliquot_200_20261208.md). The three nonsquarefree pieces are all leaves of the **internal** Petersen tree with probability 27/2000, and all leaves of the **full** repair with probability **1/500**. Under the latter event the fourth distinguished hub piece, carrying squarefree pqr, has degree **3+Bin(3,1/4)**.

The team independently obtained the [joint conditional seam polynomial](https://github.com/eliottcassidy2000/math/blob/55987ddead55aff5058df26d0203ce1f302a3f11/research/paley-nine-conditional-five-seam-polynomial.md), including the covariance, and [the internal divisor seam](https://github.com/eliottcassidy2000/math/blob/7d1a0134867c99ce66898b5cc23e6b01dd46f2d8/research/petersen-divisor-nested-seams-and-gilbreath-half-wheel.md), including the 27 internal trees. The extra step here is the full repair: the exterior leaf attachments contribute the factor 4/27 and determine the pqr degree law.

## Other seam after conditioning

The perspective of t removes four independent duads from the internal Petersen, leaving three disjoint edges on the other six duads. For the internal tree count, weight edges from those four vertices by x. The 4×6 cross matrix C is the complement of the incidence of vertices versus edges of K4. The four isolated vertices' Laplacian block is 3xI. On the six-vertex side let M be the matching adjacency (complement on the K4 duads). After the four-vertex block is eliminated, the Laplacian is
```
(1+2x)I − M − (x/3) CᵀC.
```
On constants this vanishes. The three-dimensional zero-sum symbol range has M=−I, CᵀC=2I; the remaining two dimensions have M=I, CᵀC=0. So the cofactor, including the eliminated block factor, is proportional to x⁶(2+4x/3)³. The internal crossing count is 6+Bin(3,2/5).

The outside piece st contributes one to X_t. Each of the other four outside pieces has three of its six choices through t and contributes one with probability 1/2, independently of the internal tree and of the other outside pieces. Every graph edge lies in precisely four of the six seams; equivalently each tree edge contributes four to ΣX, so ΣX=56. After conditioning the other five counts are exchangeable and sum to 51. Their common variance is 3(2/5)(3/5)+4(1/2)(1/2)=43/25, and zero variance of their sum gives the covariance.

## Divisor marks distinguish what the degree-four hub forgets

In the K5 labeling on symbols 0,P,Q,R,∞, the nonsquarefree labels occupy ∞P,∞Q,∞R, and pqr occupies ∞0. Delete the three nonsquarefree duads from the internal Petersen. The other six duads on {0,P,Q,R} form three disjoint edges. The remaining hub duad ∞0 attaches to one endpoint of each edge, so the seven-vertex core is already a tree. A Petersen tree with the three deleted duads leaves is therefore obtained in exactly 3³ ways: each leaf has three allowable neighbors, none of them a deleted vertex. There are 2000 Petersen spanning trees from its Laplacian spectrum 0,2⁵,5⁴.

For the three pieces to remain leaves in the full repair, each of the five outside attachments must avoid them. At ∞ there are six choices; at P,Q,R there are four each; at 0 there are three. Thus conditional on the internal leaf event the outside avoidance probability is 1·(4/6)³·(3/6)=4/27. The extra marked squarefree vertex cannot receive any of the three deleted Petersen leaves, and its core degree is three. Exactly the outside leaves indexed by P,Q,R can attach to it, each with probability 1/4 after avoidance. This gives the claimed degree law.

The archive equality F=U+S says here that the three nonsquarefree proper divisors match the three prime divisors *in count*. It is not a disjoint decomposition of divisor sets: the prime divisors are already among the squarefree divisors. The transferred mark is the 3+1 partition of a named K5 star. It is not an arithmetic sampling law for p,q,r or a claim about unmarked sphere counts.

Independent enumeration of the 2000 internal trees gave crossing-count frequencies 432,864,576,128 for 6,7,8,9. On the 1152 exterior attachment vectors satisfying avoidance, the pqr degree counts are 486,486,162,18 for 3,4,5,6. These exactly replay both product laws.
