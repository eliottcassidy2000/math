# Actual leaf messages sharpen the asymmetric tilt ceiling

Extend [Erdős's saturated-fork obstruction](./erdos-tree-broadcast-saturated-fork-two-edge-bound.md) by distinguishing an observed side child from a side child with only its leaves observable.

Let K have rows (a,p),(q,b), with all entries positive, a=1-p, b=1-q and lambda=ab-pq>0. Put f(x)=log[(q+b exp x)/(a+p exp x)]. It increases, f(0)=0, f'(0)=lambda, and sup f'=rho<1. A vertex's descendant log-likelihood ratio is the sum of f applied to its child messages. Leaf messages are 0 when unread, and -/+infinity for an observed 0/1. Adaptive query addresses add no extra evidence after the answers are fixed.

For a homogeneous d-ary tree, define u_r^±=(d f)^r(±infinity). Every height-r message is between those exact endpoints, attained by unanimous full boundary assignments. They converge monotonically to the extremal fixed points u^± of d f. The contraction along the tilted edge entering a vertex with descendant message x is f'(x); multiply these exact binary-channel contrasts along the path. Thus the supremum of history-conditioned root-to-next-leaf TV contrasts has nth-root limsup at most max_{x in [u^-,u^+]} f'(x): take the product of the finite-height maxima and use Cesàro averaging of their logs.

If the freely optimal x*=log(aq/(pb))/2 lies outside the physical interval, this upper base is exact. Leave the target unread and reveal all other leaves unanimously at the appropriate sign. Its spine message satisfies x_0=0 and x_r=f(x_(r-1))+(d-1)f(u_(r-1)^±). It converges to the matching endpoint because f has Lipschitz constant rho<1 and u^±=d f(u^±). Taking the nth root of the actual product proves sharpness. No typical-probability or adaptive threshold claim is implied.

## A sharp case where the saturation bound is far too large

For d=2 put y=exp(x/2). The fixed-point equation becomes

    p y³-b y²+a y-q=(y-1)(p y²+(p-b)y+q)=0.

At the example p=1/4000, q=99/100, the quadratic discriminant (p-b)²-4pq is negative. Hence u^-=u^+=0. The exact conditional influence base is lambda=39/4000; it is already attained by the first untilted probe. In fact the uniform all-history bound is O(lambda^n), since 2 lambda<1 and the extremal iterations converge geometrically once near zero. This does not newly prove nonreconstruction (that instance was already elementary), but replaces the relaxed per-edge base near 0.705 by the physical base 0.00975.

The [fork-selection tail](./euler-broadcast-uniform-fork-selection-budget.md) prices *typical* transcripts. The unanimity envelope instead prices even the rarest possible transcript. The [named four-cycle bank](./tree-covariance-four-cycle-bank-and-fault-thresholds.md) similarly distinguishes named geometric constraints from a free local parameter, and [varying-level broadcast](./gauss-tree-broadcast-inhomogeneous-feedback.md) distinguishes a product of edge rates from a synthetic typical edge.
