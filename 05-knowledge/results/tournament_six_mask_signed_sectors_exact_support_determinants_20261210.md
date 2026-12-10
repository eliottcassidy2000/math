# Six-mask signed sectors by exact support determinants

This independently certifies [the sharp six-mask formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796882429367659) and distinguishes all six signed objective classes. No floating-point exclusion is used. The continuous ray maxima are:

| normalized coefficient code | exact ray maximum per \(n^2\) |
|---:|---:|
| 0 | \(35/24\) |
| 2 | \(31/24\) |
| 4 | \(29/24\) |
| 10 | \(25/24\) |
| 40 | \(9/8\) |
| 41 | \(23/24\) |

The transitive sector retains its exact \(35/24\) bound even if each unit of population outside the prefix rays receives a bonus of \(1/2\) in the normalized problem. In other words, occupying \(h\) nonprefix vertices loses at least \(nh/2\) compared with the continuous leading term. These are **exact ray** maxima for the signed sectors; the nontransitive values are upper bounds, not asserted as exact integer regular-tournament maxima.

## Why the finite certificate is exhaustive

Let \(C_{ij}=|r_i^{\mathsf T}Wr_j|/4\) on the 32 antipodal rays and choose nonnegative weights \(x_i\) summing to one. Maximize \(\sum_{i<j}C_{ij}x_ix_j+\sum_i b_i x_i\). An optimum of smallest support is a strict quadratic maximum on its support plane: the Hessian is nonpositive on the plane, and if some nonzero direction gives zero curvature, the linear change is also zero by stationarity. Moving to the boundary would preserve the value and remove a coordinate. Also, its support has only positive between-ray weights: a zero pair admits a zero-curvature transfer.

Fix the smallest index \(o\) of the support, and eliminate its population. Put \(M=2C\), \(B_{ij}=M_{oi}+M_{oj}-M_{ij}\) on the other support indices, and \(L_i=M_{oi}+2(b_i-b_o)\). The strict maximum requires \(B\) positive definite; its nonbase populations are \(B^{-1}L\), and the value is \(b_o+L^{\mathsf T}B^{-1}L/4\). It suffices to grow supports with positive leading principal determinants, calculate those populations exactly, and compare the feasible values. This gives a reusable pruning rule: among all pairwise compatible supports, only approximately 20,000 to 50,000 survive the determinant test for each six-mask class.

At a support step with determinant \(d\) and adjugate \(J\), appending column \(w\) and diagonal \(v\) gives new determinant \(e=vd-w^{\mathsf T}Jw\). If \(g=Jw\), the new adjugate has top-left \((eJ+gg^{\mathsf T})/d\), last column above its diagonal \(-g\), and last diagonal \(d\). This is integral and makes the certification a sequence of tiny exact Schur tests.

## Replay

~~~python
from itertools import permutations
from fractions import Fraction

n = 6
edges = [(i,j) for i in range(1,n) for j in range(i+1,n)]
def objective(code):
    W = [[(i<j)-(i>j) for j in range(n)] for i in range(n)]
    for k,(i,j) in enumerate(edges):
        if code>>k&1:
            W[i][j],W[j][i]=-1,1
    return W

P = list(permutations(range(n)))
seen=set()
reps=[]
for c in range(1<<len(edges)):
    if c in seen: continue
    reps.append(c)
    W=objective(c)
    for q in P:
        seen.add(sum((W[q[i]][q[j]]*W[q[0]][q[i]]*W[q[0]][q[j]]<0)<<k
                     for k,(i,j) in enumerate(edges)))
assert reps==[0,2,4,10,40,41]

R=[[1]+[1 if i>>j&1 else -1 for j in range(5)] for i in range(32)]
prefix={0,1,3,7,15,31}
def certify(code,penalty=False):
    W=objective(code)
    M=[[abs(sum(x[i]*W[i][j]*y[j] for i in range(n) for j in range(n)))//2
        for y in R] for x in R]
    b=[int(penalty and i not in prefix) for i in range(32)] # twice the bonus
    best=Fraction(0)
    def go(o,S,d,J,N):
        nonlocal best
        L=[M[o][i]+b[i]-b[o] for i in S]
        Y=[sum(u*v for u,v in zip(row,L)) for row in J]
        if all(y>=0 for y in Y) and sum(Y)<=d:
            z=Fraction(2*b[o]*d+sum(u*v for u,v in zip(L,Y)),4*d)
            best=max(best,z)
        for t,k in enumerate(N):
            w=[M[o][i]+M[o][k]-M[i][k] for i in S]
            g=[sum(u*v for u,v in zip(row,w)) for row in J]
            e=2*M[o][k]*d-sum(u*v for u,v in zip(w,g))
            if e<=0: continue
            new=[[(e*x+g[i]*g[j])//d for j,x in enumerate(row)]+[-g[i]]
                 for i,row in enumerate(J)]
            new.append([-x for x in g]+[d])
            go(o,S+[k],e,new,[j for j in N[t+1:] if M[k][j]])
    for o in range(32):
        go(o,[],1,[],[j for j in range(o+1,32) if M[o][j]])
    return best

assert [certify(c) for c in reps]==[Fraction(v,24) for v in (35,31,29,25,27,23)]
assert certify(0,True)==Fraction(35,24)
~~~

The best nontransitive upper value \(31n^2/24\) cannot beat the [prefix-ray integer rounding](tournament_five_mask_sharp_joint_law_and_general_cyclic_lower_bound_20261210.md) for \(n\ge3\), since the rounding loss is at most \(35/24\). One outside vertex loses at least \(n/2\) in the transitive sector, again more than the rounding loss for \(n\ge3\). Thus this certificate also gives the exact unsigned law \((35n^2-36+\gcd(6,n)^2)/24\) for odd \(n\); \(n=1\) is direct.
