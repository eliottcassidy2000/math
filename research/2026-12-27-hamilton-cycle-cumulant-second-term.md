# Second-order quenched simple-cycle cumulants

Fix q>=3 and let C,h be the actual conditional Hamilton-path arc covariance
and mean-load vector of a uniform random n-tournament. For a simple cycle
on q independent sample labels let kappa_q be the mixed overlap cumulant.
Then in probability

    kappa_q = 2^(q-1)n^(2-q) [1+(q^2+q-5)/n+o_p(1/n)].

For q=2 the analogous variance formula holds:
Var(|P_1 intersect P_2||T)=2[1+1/n+o_p(1/n)].

Here is an independent audit of the second coefficient, including
the low-rank trace replacement. The [marked Walsh contact proof](https://github.com/eliottcassidy2000/math/commit/92f0a856385c2fb62398eb39ed8914d16304a99a)
provides the basic estimates. All matrices below retain actual oriented
arc labels.

## 1. Leading load variance

Let m=2/n, delta=h-m*1, and V_1=sum delta_e^2.
For e=u->v, write s_i for the skew score outdegree minus indegree.
The degree-one part of Z_e-Z, where Z_e is the normalized count
conditioned to use e and Z=H/EH, is exactly

    L_e=(s_v-s_u+2)/(n-1)

on the event e is present. The two allowable attachments are a
predecessor of u and a successor of v; each has probability 1/(n-1).
The unmarked Z has zero linear part by reversal.

The remaining terms R_e have squared L2 norm O(n^-2), uniformly in
prescribed oriented e. To check this directly with the contact proof:
a k>=2 support not touching e has a first denominator difference
O(k/n), hence squared contribution at most O(n^-2) after factorial
summation. A touching support with c<=k-1 components gains an extra
n^-1 in the count majorant n^(c-k), and another n^-1 from touching
the two fixed endpoints. More precisely
n^(c-k)/c!<=k/(n k!) when c<k, by comparing k!/c!<=k*n^(k-c-1).
For c=k the support is a disjoint matching; all components not
touching the prescribed edge have odd length and cancel. For k>=2
a surviving coefficient must consequently touch BOTH endpoints,
which costs O(k^2/n^2); the unmarked coefficient vanishes for such
a matching. The same bounds survive any fixed exponential coefficient
weight, since the factorial majorant dominates all these polynomial
factors. This also applies to the first difference Z_e-Z, whose
weighted squared norm is O(n^-1).

The elementary even-power hypercontractivity in the contact proof
therefore gives uniform L^p first-difference O_p(n^-1/2) for each fixed
even p (notation here means an L^p norm bound with constant depending
on p). Union-bounding over O(n^2) orientations with p>4 yields
max_e|Z_e-Z|=o_p(1). Thus max|delta_e|=o_p(1/n) on Z>=1/2.

By Markov sum_e R_e^2=O_p(1), and

    sum_{u->v}(s_v-s_u+2)^2
       =(n-4)sum_i s_i^2+4M.

Indeed sum_{unordered pairs}(s_v-s_u)^2=n sum_i s_i^2 since sum s_i=0,
and sum_{u->v}(s_v-s_u)=-sum_i s_i^2. The skew score square sum
has mean n(n-1) and variance 4n*C(n-1,2)=O(n^3), by orthogonality
of its distinct two-edge Walsh monomials. Therefore
sum L_e^2/n ->1 in probability. Cauchy gives sum L_e R_e=O_p(sqrt(n)).
Since delta_e=m(L_e+R_e)/Z, and Z->1, we obtain

    n V_1 -> 4.                                            (1)

## 2. Decompose the actual covariance

Let D=diag(h_e(1-h_e)), W the symmetric 0/1 adjacency matrix of
distinct arcs with the same tail OR same head, and R a zero-diagonal
remainder. Then

    C=D-m^2 W+R,
    ||R||F=O_p(1/n), ||m^2 W||F=O(n^-1/2),
    ||C||op, ||D||op, ||m^2 W||op, ||R||op=O_p(1/n),
    ||D-mI||op=o_p(1/n).

For disjoint arcs the Frobenius claim is exactly the mixed forced-edge
difference estimate from the contact proof. For intersecting arcs,
incompatible pairs have h_ef=0. Compatible ones are forced two-edge
directed paths, a single ordered block. The same normalized Walsh
argument applies: on supports touching none of the (at most three)
prescribed vertices there is only a denominator shift from 0 to 2,
while touching supports are at most O(k/n) of the forest majorant.
Thus ||Z_B-Z||_2=O(n^-1/2) for such B. On Z>=1/2,
E[1_{Z>=1/2}|h_ef-m^2|^2]=O(n^-5) for each compatible f,e;
here h_ef=4/(n(n-1)) Z_B/Z, and restricting to actual directions costs
only a constant. There are O(n^3) such pairs, giving O_p(n^-2)
summed squared error. In both compatible and incompatible cases
replacing h_e h_f by m^2 adds squared error O_p(n^-2) in the
adjacent-pair bank: max h_e=O_p(1/n), each arc has O(n) neighbors,
so the squared product differences sum to O_p(n*m^2*V_1).
This proves the Frobenius decomposition. W has maximum row sum O(n),
O(n^3) nonzero entries, and no diagonal; the other bounds follow.

## 3. Trace replacement without a low-rank insertion assumption

Expand tr(C^q) as words in D, -m^2 W, R. A word with only one
offdiagonal factor has zero trace. Every word involving R and at
least one other offdiagonal factor has absolute trace at most

    O_p(n^-1) O_p(n^-1/2) O_p(n^(-(q-2)))
       = o_p(n^(1-q))

by two Frobenius bounds and q-2 operator bounds. (If both factors
are R the bound is smaller.) For words with at least two W factors,
replace every D by mI. The total error is o_p(n^(1-q)), since each
telescoping replacement has a factor D-mI of operator norm o_p(1/n),
two W factors with combined squared Frobenius norm O(1/n), and all
remaining factors of op norm O_p(1/n). For q=2 there is no such
replacement to make. Consequently

    tr(C^q)=tr(D^q)+sum_{k=2}^q C(q,k)m^(q-k)(-m^2)^k tr(W^k)
               +o_p(n^(1-q)).                             (2)

This cleanly separates the diagonal Taylor calculation from the
incompatibility contribution. It does not commute the original matrices.

Write G=W+2I=B_out^t B_out+B_in^t B_in with the two named arc incidence
matrices. Their stacked Gram in vertex space has diagonal out- and
indegrees and offdiagonal blocks the tournament adjacency matrix and
its transpose. After division by n the squared Frobenius distance
to (1/2) I_(2n) is O_p(1): the diagonal contribution follows from
sum s_i^2=O_p(n^2), and there are at most 2n^2 offdiagonal 0/1 contacts.
Its operator norm is bounded (from the row sum, prior to division
by n), so for each fixed k>=2 its trace power is
2n*(1/2)^k+o_p(n) (Cauchy on eigenvalue deviations suffices).
Nonzero eigenvalues of the two Grams agree. Replacing G by G-2I
subtracts only O_p(n^k+n^2) from tr(G^k), negligible relative n^(k+1).
Thus

    tr(W^k)=(2^(1-k)+o_p(1)) n^(k+1),  k>=2.

The sum in (2) is therefore
2^(q+1)n^(1-q) sum_{k=2}^q (-1)^k C(q,k)
=(q-1)2^(q+1)n^(1-q)+o_p(n^(1-q)).

## 4. Diagonal and final constant

Because sum delta=0, max|delta|=o_p(1/n), and (1),
    
    sum h_e^q = M m^q + C(q,2) m^(q-2) V_1 + o_p(n^(1-q)),
    tr(D^q) = sum h_e^q - q sum h_e^(q+1) + O(sum h_e^(q+2))
            = M m^q + 2^q [C(q,2)-q] n^(1-q)+o_p(n^(1-q)).

The Taylor remainder also works for q=2 (zero remainder in the
first expansion). Add the wedge term from (2); the total coefficient
beyond M m^q is 2^q[C(q,2)+q-2]. Since M m^q=
2^(q-1)n^(2-q)(1-1/n), this is the asserted q^2+q-5.

Finally kappa_q=tr(C^q)+q h^t C^(q-1)h by the simple-cycle connected
partition identity; for q=2 it is the elementary variance identity.
The chain term is O_p(n^-q) because C1=0, V_1=O_p(1/n) and
||C||op=O_p(1/n). This is negligible here. Examples: q=2 gives
2+2/n+o_p(1/n), q=3 gives 4/n+28/n^2+o_p(n^-2), q=4 gives
8/n^2+120/n^3+o_p(n^-3).

No pooled expansion or planted higher-order moments are used.
The coefficient depends on the actual two named incompatibility
incidences, not merely on fixed sample cardinality or mean load.
