# Bounded-displacement self-embeddings of the bare Rule 30 tower are trivial

Let f be an induced self-embedding of the infinite one-vertex Rule 30 tournament on 0,1,..., with arc i->j for i<j precisely when B_(j-1)(i)=1. If sup_i |f(i)-i| is finite, then f is the identity. The proof does not assume f is increasing, surjective, root-preserving, or even eventually periodic. Full rigidity without a displacement bound remains open.

## Dyadic limits of the displacement

Choose an integer C with |f(i)-i|<=C. For each d in [-C,C], let E_d be the set of 2-adic limit points of j-1 along arbitrarily late j for which f(j)-j=d. Each E_d is closed and the finitely many E_d cover all 2-adic integers: approach any phase along unbounded j and use a subsequence of constant displacement.

For any alpha in E_d, and any fixed index i, preservation of the arc to those late j gives

    B_alpha(i) = B_(alpha+d)(f(i)).

The two traces are defined at 2-adic times by their pure finite dyadic clocks. For a sufficiently late j both arc comparisons are oriented by the older index, since f is injective; then continuity of the finite clocks gives the equality. In particular, when alpha is an integer t with t,t+d>=0, the finite nonzero supports satisfy

    f(S_t) = S_(t+d) intersect image(f).

Here S_t has greatest element exactly 2t by the left physical boundary. The image is cofinite: for N>=C, the N-C+1 vertices 0,...,N-C all land in 0,...,N, so at most C old labels are ever missed.

## The extreme shifts cannot have interior

Let I be the nonempty set of displacements d for which E_d has nonempty interior, and put L=min I and U=max I. The union F of the other E_d is closed and nowhere dense. Fix any d in I. Inside a nonempty clopen subset of E_d, choose a smaller nonempty clopen set on which every 2t+k-1 for -2C<=k<=0 avoids F. This is possible because each affine map t->2t+k-1 is open onto a clopen set, so its preimage of F is nowhere dense, and only finitely many k are involved.

On that smaller set, for all sufficiently large integer t, the actual displacements f(2t+k)-(2t+k) belong to I for the whole interval -2C<=k<=0. To see this, its affine images are compact clopen sets disjoint from the corresponding limit sets; an infinite sequence of bad displacement occurrences there would have a limit point there. Take such a large t. Every address below 2t-2C maps below f(2t), so the maximum of f(S_t) comes from that short interval. Thus

    2t+L <= max f(S_t) <= 2t+U.

But t lies in E_d, and cofinite image means that for sufficiently large t the maximum of S_(t+d) belongs to image(f). The support equality therefore gives max f(S_t)=2(t+d). Hence L<=2d<=U for *every* d in I. With d=L and d=U this forces L>=0 and U<=0, so I={0}.

If nonzero motion remained, the [support theorem](euclid_rule30_bare_tower_automorphism_support_20261211.md) would give a whole eventual dyadic progression of moved vertices. Its phase closure is a nonempty clopen ball contained in the finite union of E_d over d!=0. This contradicts the conclusion that each such E_d has empty interior. Therefore f is the identity.

The key distinction is between a shift that occurs on an open set of limiting phases and a shift confined to a thin closed set. A bound on displacement alone does not imply periodicity, so directly applying a translation argument would not suffice.
