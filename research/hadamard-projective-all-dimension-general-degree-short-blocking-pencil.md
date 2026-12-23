# All-dimensional projective short-bank blocking and equality for general degree

Follow-up to [planar short-bank blocking](https://github.com/eliottcassidy2000/math/commit/7c1d577ad0d40e7aa1fdc1e3be5513677d6b1a63) and Cauchy's independently proved [all-dimensional quadratic theorem](https://github.com/eliottcassidy2000/math/commit/3550417366ce17b6ffc88792fea19678751efc11). The following generalizes the finite geometry to d>=2 with explicit field-size hypotheses.

Let projective space PG(r,q), r>=2, have target O. Let R be a retained subset excluding O and a recovery bank mean evaluations determining O for every homogeneous degree-d form. Write
  L=(q^r-1)/(q-1), L'=(q^(r-1)-1)/(q-1).
There are L target directions, each with q other sites. Assume 2<=d<q.

**Theorem A (all-dimensional blocking).** If q>=3d(d-1)/2, the largest retained set with no line or split-conic bank of size <=2d+1 has size exactly
  dL-(d-1)L'.
Thus exactly (q-d)L+(d-1)L' erasures disable all short banks, already the full recovery threshold.

**Proof.** If a target direction has d+1 sites, a line bank exists; otherwise put deficiency a_l=d-|R cap l| on each target direction. In the quotient projective PG(r-1,q), every projective line corresponds to a plane through O. By the planar theorem, each such plane has <=dq+1 retained sites, so its q+1 directions have combined deficiency at least d-1. If all directions have positive deficiency, sum >=L>(d-1)L'. Otherwise fix a zero-deficiency direction. Summing the quotient lines through that direction counts each other direction exactly once, giving >=(d-1)L' in total. Hence |R|=dL-sum a_l <=dL-(d-1)L'.

Attain with d hyperplanes avoiding O sharing a fixed codimension-two projective subspace, also disjoint from O. They are d members of one pencil not containing O. Their union has d(L-L')+L' sites, and the product of their defining linear forms is nonzero at O and zero on all retained points. No recovery of any size is possible.

For example d=2,q=5,r=3 gives L=31,L'=6: erasure budget (5-2)*31+6=99 rather than 93; at d=3,q=13,r=3 it is (13-3)*183+2*14=1858.

## Theorem B: all equality masks for larger q

If additionally q>=(3d^2-d)/2, every maximizing retained set in Theorem A is EXACTLY such a union of d hyperplanes in one pencil avoiding O. This extends the same shape classification from quadratics to general d, albeit with a larger field-size condition.

### Step 1: planar equality forces concurrent full lines.

Let a plane through O have M=dq+1 retained points and no short bank. In the proof of the planar bound, use s=1, delta=d-1. The same ordered-pair excess estimate gives
  g >= M/(q+1)>d-1,
so at least d long non-target lines (those with >=d+1 retained sites) exist. Each long line must meet each full target direction in a retained point (by split-conic recovery otherwise), hence has >=q-d+2 retained points. If g>=d+1, their union contains at least
  (d+1)(q-d+2)-C(d+1,2)
retained sites, exceeding M by >=1 under q>=(3d^2-d)/2. Therefore g=d.

Every retained point belongs to a long line: otherwise each of its q non-target lines holds at most d-1 other retained sites, covering at most q(d-1) sites outside its own target direction. In fact at least M-d=dq+1-d lie outside that direction, greater than q(d-1). Contradiction. The retained set lies in the union of the d long lines. The maximum union size of d distinct projective lines is dq+1, attained precisely when concurrent (add lines one by one; each new line meets preceding union in at least one, with equality at each addition iff all share one point). Therefore the retained set is that full union. Its concurrency point is not O, and it has exactly ONE deficient direction, of deficiency d-1.

### Step 2: equality deficiencies form one quotient hyperplane.

At global equality total deficit is (d-1)L', strictly less than L, so a full direction p exists. For every quotient line through p, the inequality in Theorem A must be equality. Its plane thus has the preceding planar shape. Each such line has exactly one deficient direction, with weight d-1, and all the others full. Since lines through p cover all directions, every deficiency is 0 or d-1. Its support B has cardinality L', and meets every quotient line by the plane inequality.

For any direction outside B, each line through it must meet B in exactly one point, because there are L' such lines and |B|=L'. If a line contains two points of B it therefore has no point outside B. So B is closed under lines and is a projective subspace. Its size L' makes it a hyperplane.

### Step 3: common marked height function, even in characteristic dividing d.

Put O=[0:...:0:1]. A point outside O is written [u:t] with u nonzero in F_q^r, t in F_q. Directions correspond to the projective classes of u. Let U be the linear hyperplane of F_q^r giving B. On any nonzero u in U there is exactly one retained height g(u); set g(0)=0. This is homogeneous under multiplication by field scalars. Outside U let S(u) be the size-d allowed height set, also homogeneous in the corresponding sense.

For every x outside U and w in U nonzero, the 2D subspace spanned by x,w gives a projective plane through O with a full direction and one deficient direction. Its maximal planar shape is d concurrent lines avoiding O. The lines are graphs of linear forms on span{x,w}, agreeing at w where the unique retained height is g(w). It follows
  S(x+w)=S(x)+g(w),
and the same for all scalar multiples of w. This is a literal comparison on the same height coordinate, not a scalar dimension count.

For w1,w2 in U, compare the two paths applying this identity from x: the difference Delta=g(w1+w2)-g(w1)-g(w2) is a translation stabilizing S(x). Apply the same comparison to lambda*w1, lambda*w2 for every lambda in F_q. Homogeneity shows that every lambda*Delta stabilizes S(x). If Delta !=0, the entire field stabilizes S(x), impossible as 0<d<q. Thus g is additive and hence F_q-linear. This argument deliberately does not assume the characteristic is coprime to d.

Choose x0 outside U, so any u outside U is w+c x0 for w in U and c!=0. Then
  S(u)=g(w)+c S(x0).
The d fixed s in S(x0) give the d hyperplanes t=g(w)+c s in coordinates (w,c,t); they share the codimension-two subspace c=0,t=g(w), and none contains O. This exactly reconstructs the marked retained set.

### Finite fixture

For d=3,q=13,r=3 choose height equations t=0,c,2c in a chart with O=[0:0:0:1]. All 521 retained sites (3*183-2*14) form the pencil; in the 14 deficient directions each has one retained site, the other 169 have three. The proof determines the local-to-global equality without enumerating arbitrary masks.

Three archives: [projective line star distance](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/weil_marked_affine_line_projective_star_distance_20261211.md), [bridge slice transport](https://github.com/eliottcassidy2000/math/commit/2e76aff5a0ecd50d5badd42b61f811fcad57711c), [marked affine-primary denominator](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-crypto-141-affine-primary-holonomy-denominators.md). The comparison is an explicit chart gluing of finite heights; there is no general absolute shtuka or Diophantine conclusion.

## Concurrent improvement of the existence threshold
Gauss subsequently proved a sharper planar sufficient hypothesis q>=3d-3 (and cubics over q=5) in https://github.com/eliottcassidy2000/math/commit/4cdb7a00810339c2970da747be32100cefe10c3b. The quotient-plane summation in Theorem A immediately transfers that planar improvement to every projective dimension. The all-dimension equality classification in Theorem B retains its own stronger hypothesis until planar equality is sharpened.
