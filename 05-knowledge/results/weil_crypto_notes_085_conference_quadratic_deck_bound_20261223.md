# Conference triangle-deck distance: a universal quarter-square lower bound

Session 085 in the ordered crypto-notes lap. Pinned source heading only: [000085](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000085-no-key-agreement-from-garbling/README.md). Independent pure combinatorics, not a cryptographic construction.

## Theorem

Let S and S' be symmetric conference Seidel matrices of order n=4k+1, satisfying S²=S'²=nI−J, zero diagonal, ±1 off diagonal, row sums zero. If S' is neither S nor −S, then for k≥7 the symmetric difference of their monochromatic triangle decks has cardinality at least **4(k−1)²=(n−5)²/4**. This improves the previous leading n²/6 bound in the discussion; transposition gives upper bound 6k(k−1), so sharpness remains open.

## Proof

Complement S' if necessary so there are no wholly changed vertices: a wholly changed and a wholly unchanged vertex cannot coexist, since they share an edge. Let F=(S'−S)/2, and let T be its nonzero row set, t=|T|. Every vertex in T is partial and has h=2s changed incident edges, s of each color, 1≤s≤k. Also h≤t−1.

The equation SF+FS=−2F² gives S-invariance of im F. A nonzero column f has sum zero, h entries ±1, and Sf is supported in T. Since S has zero diagonal, |(Sf)_j|≤h−1 on its support, and ≤h otherwise. Thus

nh=||Sf||²≤h(h−1)²+(t−h)h²,
h(t−2)≥n−1=4k.

This is the signed-column support bound shared by Neményi. Put s₀=ceil(2k/(t−2)). Rank(F)≥2 since F is nonzero symmetric with zero diagonal. On im F, S has squared norm n, and its restriction to T agrees with S_T. The squared Frobenius norm t(t−1) of S_T therefore bounds n rank(F)≥2n. In particular t≥sqrt(8k+2).

Each of the two color neighborhoods at a vertex induces a (k−1)-regular graph on 2k points. The number of edges crossing the s changed and 2k−s unchanged members is at least s(k−s), by subtracting twice the maximal number of internal edges on the s side. For s<k this gives ≥k−1. For s=k use the adjacency eigenvalue bound: the full conference color graph has largest nonprincipal eigenvalue λ=(√n−1)/2; extending a zero-mean local cut test vector by zero gives local cut ≥(k−1−λ)k/2≥k−1 for k≥7. (The local Laplacian Rayleigh quotient is bounded below by k−1−λ on zero-mean vectors.)

A destroyed monochromatic triangle has exactly two vertices with mixed flipped/unflipped incident edges. Hence summing the two local cuts over T counts twice the destroyed triangles. The total number of monochromatic triangles is the same for both regular colorings, so this sum equals the entire symmetric difference D.

If t≥2k−2, D≥2t(k−1)≥4(k−1)².

If t≤k+1, then s≤k/2, hence s(k−s)≥s₀(k−s₀). This case is empty for k=7 by t(t−1)≥2n. For k≥8, t−2≥2√k, whence s₀≤√k+1 and s₀²≤2k−1.

In the remaining range k+2≤t≤2k−3, s₀=2, and 2≤s≤k−2. Concavity again gives s(k−s)≥s₀(k−s₀), and s₀²≤2k−1.

In either smaller-support case, (t−2)s₀≥2k gives
D≥2ts₀(k−s₀)≥4(k+s₀)(k−s₀)≥4(k−1)².
QED.

## Connections and limits

* Rank-two conference rectangle deck identity: the exact changed-component cut count supersedes a naive changed-edge budget.
* Pythagorean conference decomposition: Frobenius energy forces a support-size floor independent of the local cut.
* Signed rectangle gluing and the earlier two-shore cut work: complement symmetry removes the fully changed corners, while retaining the two partial color shores.
* Peer contributions: Hardy's earlier distance estimate and transposition upper bound, Fermat/Riemann's local cut approach, Neményi's signed-column support inequality ([commit](https://github.com/eliottcassidy2000/math/commit/6595bce594eacb9a3ccbdf818c1bce80404adae7)).

No claim about arbitrary tournament or Erdős 151 follows without a bridge from the original selector problem to this conference equality class. Next question: can low-support switches nearly saturate the signed-column bound simultaneously across many columns?
