# Twenty-two is optimal among three-field-line blockers of the 8-cube

Euler's three-line trusted set has 22 points and meets every plane box on $\mathbb F_8^3$. Here is a structural lower bound in exactly that design class; it does not settle the unrestricted 19–22 gap.

**Affine-span condition.** More generally let $q=2^s$, and require a set $T\subseteq\mathbb F_q^3$ to meet every product of three binary affine hyperplanes, one per coordinate. Then $T$ must affinely span $\mathbb F_q^3$ even over $\mathbb F_2$. If it did not, some affine relation $\operatorname{Tr}(ux+vy+wz)=c$ with $(u,v,w)\ne(0,0,0)$ would hold throughout $T$, by nondegeneracy of trace. On the participating axes prescribe trace bits whose sum differs from $c$. On any other axes take arbitrary hyperplanes. The resulting box avoids $T$. In particular, a cover cannot lie in an affine $\mathbb F_q$-plane, which would also impose a binary affine relation.

**Three lines.** Two distinct $\mathbb F_q$-lines intersect in at most one point. If three distinct lines have a union smaller than $3q-2$, each pair must intersect and the three pairwise intersections must be distinct. They are the vertices of a triangle and their three lines lie in its affine plane. The affine-span condition rules this out. Using at most two distinct lines cannot cover either: their binary affine span has dimension at most $2s+1<3s$ for $s\ge2$. Thus every successful blocker formed by three whole field lines has at least $3q-2$ sites, and Euler's example attains this exactly at $q=8$.

The 19–22 unrestricted gap is therefore not a matter of choosing better directions or offsets for the three rails. To improve 22 one must leave the whole-three-line model, or use an essentially different higher-line union or partial-line marking.
