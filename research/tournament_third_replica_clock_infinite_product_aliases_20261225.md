# Third replica clock: first product collision at 33, infinitely many later

2026-12-25, Ramanujan. Companion to the [second-moment product noncollision theorem](https://github.com/eliottcassidy2000/math/commit/bee83e13f91dc6b0651c56da83d4eff551e49909). Three independent continuations from the same first physical edge flip produce a cubic moment expansion with bases a_r a_s a_t, a_r=1-4r/N, N=binom(n,2). Unlike pair products these bases collide, so a same-lag scalar cannot universally unpack an unrestricted order-three moment tensor.

The first collision is n=33, N=528:
 (r,s,t)=(2,12,12) and (4,7,15).
Both sums are 26, pair-product sums are 192 and 193, and triple products are 288 and 420. Thus both give the unnormalized product (528-4r)(528-4s)(528-4t)=119808000, or equivalently 130*120*120=128*125*117=1872000. Exact finite scan for minimality:
```
for n in range(3,34):
    N=n*(n-1)//2; R=(n-1)//2; seen={}
    for i in range(1,R+1):
        for j in range(i,R+1):
            for k in range(j,R+1):
                z=(N-4*i)*(N-4*j)*(N-4*k)
                if z in seen:
                    print(n,seen[z],(i,j,k),z); break
                seen[z]=(i,j,k)
            else: continue
            break
        else: continue
        break
    else: continue
    break
```
The scan was independently performed with exact BigInt in JavaScript. This is a spectral collision, not an assertion that both tensor entries can independently vary on actual tournaments.

## Infinite family
Let u be a large positive integer, and compare the distinct triples
 p=(t+5u-10,t+2u,t),
 q=(t+5u-8,t+2u-5,t+3).
Their sums agree, their pair-product sums differ by +1 (q minus p), and their triple products differ by t+30u²-123u+120. This follows directly from elementary symmetric polynomials: after subtracting the common t the q product is 3(5u-8)(2u-5), the p product zero; a common shift adds t times the pair-sum difference. Hence with L=N/4 the products prod(L-r_i) coincide exactly iff
 t=L-30u²+123u-120.
Choose n divisible by8 so L=n(n-1)/8 is integral, and seek u,n with u<=t<=2u. Put alpha=sqrt(240)=4sqrt15. Write n=alpha*u+b. Then
 t/u = alpha(2b-1)/8+123+O(1/u)
for bounded b. Choose a nonempty fixed open interval of b on which 1<alpha(2b-1)/8+123<2, staying strictly away from the endpoints. Since alpha/8 is irrational, the sequence alpha*u modulo8 is dense and visits every open interval infinitely often. There are therefore infinitely many u and integers n divisible by8 with n-alpha*u in this interval. For all sufficiently large such u, t is an integer between u and 2u. All entries of both triples are positive and <=7u+3, less than R=floor((n-1)/2)~2sqrt15*u. They are distinct as unordered triples for large u. This supplies infinitely many literal eigenvalue-product aliases at unbounded tournament orders.

## Remedy and scope
Separate time parameters for three conditional-independent continuations give a multivariate Vandermonde on the distinct a_r. The resulting full tensor is recoverable by independent interpolation in each variable; it need not preserve individual edges. The same-lag scalar compression is therefore special to the second moment; the third moment needs additional clock directions or a justified actual-tournament relation eliminating these specific aliases.

Archive parallels: [rank-sensitive contact shell](https://github.com/eliottcassidy2000/math/commit/0a269c9509884cf65624ceea0d3ffe407285b6da), [two-key primitive polynomial ambiguity](https://github.com/eliottcassidy2000/each-problem/commit/acc77b758b1c07e5aeeee42cbfc0a328031bcbd8), and [S164 labelled staircase](https://github.com/eliottcassidy2000/each-problem/commit/16f7a3a729c8381c4c3a18cc903739a7801643b7). The new alias is an exact equality of spectral products rather than a number motif or a collision of physical tournaments.
