# The five-probe supercritical crossover is a marked mixture

The [supercritical five-probe volume law](https://github.com/eliottcassidy2000/math/blob/ff52a820a440d8cfb313c552caeda5f8040e1a12/research/erdos935-five-probe-supercritical-log-mixture.md) identifies two competing contributions. At the final crossover they also give a sharp joint probability law. Use that note's notation R, b, a, c=1−aR and T=log(1/b); assume c T^(1/3)→ξ finite as b→0. For a uniformly sampled ε-optimal schedule, set X=max(x,y) and keep the reflection mark recording which interior gap attains X. Then X converges weakly to the mixture of:

* A positive coordinate X∈(0,R), with total mass C_R/[C_R+(ξ_+)³/6] and conditional density X²/[(1−X²)(atanh R−R)].
* An atom at X=0, of the complementary mass (ξ_+)³/[6C_R+(ξ_+)³].

Here C_R=(atanh R−R)/(3R³). The reflection mark is exactly fair, independently of the smaller and larger values, because the surplus simplex and the deficit are reflection invariant. This keeps the two interchangeable but named macroscopic cuts separate.

## A scale refines the atom

Inside the logarithmic component, the exponent A=−log X/T converges to Uniform(0,1/2). For any 0<u<v<1/2, the unnormalized near-optimal volume in the slab u<A<v, divided by b³, tends to (ξ_+)³(v−u)/3. In that slab the large interior coordinate satisfies b^v<X<b^u, hence X→0 and X≫√b. When ξ>0, c is of order T^(-1/3) and dominates X uniformly in the slab. Scale the two boundary variables and the small interior variable by

    P=p/(bc),    Q=q/(bc),    Y=X·min(x,y)/(bc),

after orienting so x=X. Their normalized deficit tends uniformly on compact load sets to P+Q+Y≤1. The Jacobian is (bc)³/X, original-coordinate corrections tend to one, and reflection gives a factor two. Thus the slab coefficient is 2(c³T)(v−u)/3!, and the tuple (P,Q,Y) is independently uniform on that simplex. The total over A∈(0,1/2) is exactly the logarithmic part of the earlier volume. For ξ≤0 this component has zero mass; no load scaling by c is needed there.

On the positive component, after orienting x=X scale the loads instead by p(1+X)/(b X/R), q/(b X/R) and X y/(b X/R). On compact subsets of 0<X<R, the earlier exact inequality gives the same uniform load simplex, independently of X. The limiting density for X follows by retaining X in the macroscopic integral: its unnormalized density is X²/[3R³(1−X²)]. Integrate it over (0,R) to obtain C_R. Exhaust those compact subsets and the log slabs; their contributions sum to the known full volume, so the intervening scales carry no limiting mass. This avoids assuming a priori that a vanishing cut has a typical power of b.

In short, the limiting macroscopic atom hides a uniform logarithmic scale but not a uniform physical gap; the positive component carries an entirely different, surplus-dependent coordinate law. This is a statement about uniform near-optimal volume in the fully spaced pulse model, not a pointwise Erdős #935 result.
