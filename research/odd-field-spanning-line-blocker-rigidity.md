# Minimum spanning line blockers over every finite field

This extends the [binary spanning-bank rigidity](https://github.com/eliottcassidy2000/absolute-shtuka/blob/579715ed53bf5774a14698ad99a3d6ec88f51f40/notes/binary-two-space-spanning-blockers-rigidity.md). In PG(r−1,q) with r≥3, a smallest spanning set of points meeting every projective line is exactly a **whole hyperplane and one outside point**. Its size is (q^(r−1)−1)/(q−1)+1. The exact labeled count is

    [(q^r−1)/(q−1)] q^(r−1).

No Cayley-graph interpretation or binary hypothesis is needed.

Let h=(q^(r−1)−1)/(q−1) and B be a proper blocking set. From any point P outside B the h lines through P each meet B; their intersections with B partition B. Thus |B|≥h. If equality holds, every line containing two points of B is full, since otherwise an outside point on it has a double hit. Hence B is a projective subspace; its size makes it a hyperplane, which does not span. A hyperplane plus one outside point gives the upper bound.

Suppose |B|=h+1. Now every outside P has exactly one 2-secant; all its other lines meet B in exactly one point. In particular a line with ≥3 points in B is full. Fix a 2-secant ℓ with marked points a,b. Each plane Π through ℓ has exactly q+2 points in B, by counting along the pencil from an outside point of ℓ. Such a plane contains a full line of B. Otherwise its q+2 points would be an arc, and from each marked point every one of its q+1 lines would hit a second marked point. There would be no tangent anywhere. From an outside point the blocking property would then make every one of the q+1 lines a 2-secant, requiring 2(q+1)>q+2 marked points. Thus each Π through ℓ consists, on the marked side, of a full line and one extra point.

To prove consistency across the pencil, take two of the chosen plane lines L₁,L₂ whose intersections with ℓ are different. They are skew. Their 3-space Σ **contains ℓ**, hence contains an outside point and has exactly q²+q+2 marked points, by the pencil count in Σ. No plane of Σ can be completely marked: it would already use q²+q+1 points, and at least one of the two skew lines would contribute q more. For a point x∈L₂ the plane spanned by x and L₁ is therefore not fully marked. Counting from any outside point of that plane shows it has at most q+2 marked points, so its marks are exactly L₁ and x. The planes so obtained for x∈L₂ partition Σ outside L₁. It follows that the full set of marks in Σ is just L₁∪L₂, contrary to q²+q+2>2(q+1). Hence the chosen lines through ℓ all meet it at the same point, say a.

The union of these lines is B\{b}. For any two points of this union, either they are on the same chosen line or their plane with a contains two full lines, hence at least 2q+1 marks. Since any plane with an outside point has at most q+2 marks and 2q+1>q+2, their plane is fully marked. It cannot contain b, since then it would contain ℓ and one of its outside points. Thus B\{b} is closed under projective line spans and is the required hyperplane. It is unique because two different hyperplanes have union larger than h+1. Counting the hyperplanes and the outside points gives the stated formula.

The finite incidence theorem only prices the elementary two-space veto. It does not block the non-elementary cyclic repairs, whose socle has just one marked direction.
