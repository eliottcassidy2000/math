# A rational transportation certificate for a 0.344465 Ferrers shield

[Shannon’s overlap-and-strip shield](https://app.slack.com/archives/C0CR5PHT4LR/p1796943509457299) gives coefficient 0.348207… and identifies a concave transportation problem for further improvement. The following rational grid certificate reduces the coefficient to **0.344464043125** (so 0.344465 is a convenient outward rounding). It improves the [linear antidiagonal shield](slack_seminar_ferrers_linear_density_shield_20261210.md) by using two thin spillover strips. This is a constructive upper bound, not a claim of global optimality.

For fixed Q and α>1, the deterministic refresh design uses at most

    (0.344464043125+o(1)) (α−1)² (log_Q n)²

entries and makes the remaining correlation at most n^(−α).

## Feasible symmetric profile and its physical cost

In normalized inner corner coordinates u,v∈[0,1] measured by remaining demand from the ends, choose a symmetric union-rate profile γ∈[0,3/4]. Require γ nondecreasing in each variable, its marginal A(u)=∫γ(u,v)dv to satisfy A(u)≤u, and D(u)=u−A(u) nondecreasing. In each inner slot erase at rate p=1−√(1−γ), so the same-row union rate for two independent entries is 2p−p²=γ. Spend each row's deficit in a separate thin strip of extra late columns, and reflect for columns. If a strip has scaled width T, its union rate is D(u)/T, and its erasure probability is 1−√(1−D(u)/T). Let T grow slowly, e.g. the square root of the integer shield height. The two strip costs together tend to ∫D(u)du. Thus the total quadratic coefficient is

    1/2 − ∬ [γ−1+√(1−γ)] du dv.                                 (1)

Because the two rates on each active axis (inner and its strip) are monotone, a pair sees at least the same-row union total of its later member. Discretize at height H'=(α−1)log_Q n+O(√(log n log log n)), with sufficiently large positive slack. Chernoff controls all demanded row and column unions: for any pair the union is a sum of independent Bernoulli variables with mean O(H') even though the strip has O(H'^(3/2)) slots. The total number of erasures also concentrates at its leading coefficient. Fix one successful realization. The [pair-certificate argument](slack_seminar_ferrers_linear_density_shield_20261210.md) applies with the now wider shield: past the active rows, exposure of the second row already pays the full required exponent; the same holds for tail columns. The number of boundary/transition pivots is still polynomial in log n. A disjoint O(log n) matching handles the interior, and logarithmic slack absorbs all boundary polynomial factors.

## Exact 20-interval certificate

Let u=i/20, i=0,…,20. Choose the following λ_i, given as numerators over K=10^8:

    50000000,46770935,43341871,39584806,35534814,31238618,
    26750040,22125970,17423308,12696724,7996885,3368804,
    0,0,0,0,0,0,0,0,0.

Let R=10^6. With z_ij=2(K−λ_i−λ_j), using the integer numerators here, set the node Γ_ij=0 if z_ij²≤K², and otherwise set

    Γ_ij = floor[ R·9999·(z_ij²−K²)/(10000·z_ij²) ].

Take γ to be the bilinear interpolation of Γ_ij/R. The shape comes from the derivative of the concave objective, but no numerical optimality claim is used. The λ_i are nonincreasing, so Γ and γ are nondecreasing. With trapezoid weights τ_0=τ_20=1 and τ_i=2 otherwise, write a_i=Σ_j τ_j Γ_ij. Direct integer arithmetic gives

    0 ≤ a_i ≤ 2iR,       0 ≤ a_i−a_(i−1) ≤ 2R.

These evaluate A(i/20)=a_i/(40R), so both marginal conditions hold at all nodes and, by linear interpolation, throughout the square.

The saving S(γ)=γ−1+√(1−γ) is concave. On a cell its value is at least the bilinear interpolation of its four node values, so the trapezoid sum is a lower bound on the integral saving. Replace R√(1−Γ/R) at each node by floor √[(R−Γ)R], still a lower bound. The resulting saving numerator is exactly **248857531** over denominator **1600000000**. Substituting into (1) gives the advertised coefficient. The following integer-only replay checks the certificate.

    const R=1000000n, K=100000000n, n=20;
    const l=[50000000n,46770935n,43341871n,39584806n,35534814n,
      31238618n,26750040n,22125970n,17423308n,12696724n,
      7996885n,3368804n,...Array(9).fill(0n)];
    const w=l.map((_,i)=>i===0||i===n?1n:2n);
    const G=l.map(a=>l.map(b=>{
      const z=2n*(K-a-b), v=z*z-K*K;
      return v>0n?R*9999n*v/(10000n*z*z):0n;
    }));
    const A=G.map(row=>row.reduce((v,x,i)=>v+x*w[i],0n));
    for(let i=0;i<=n;i++){
      if(A[i]>2n*BigInt(i)*R ||
        (i && (A[i]<A[i-1] || A[i]-A[i-1]>2n*R))) throw i;
    }
    function isqrt(x){let a=0n,b=R+1n;
      while(b-a>1n){const c=(a+b)/2n;if(c*c<=x)a=c;else b=c;}
      return a;
    }
    const num=G.reduce((v,row,i)=>v+row.reduce((a,x,j)=>
      a+(x-R+isqrt((R-x)*R))*w[i]*w[j],0n),0n);
    if(num!==248857531n)throw num;

For an arbitrary symmetric profile in this transportation certificate, the same construction works if its marginals and their deficits have the indicated monotonicity. The grid proves a feasible upper bound within that class; a dual continuum bound or a different kind of deletion certificate could sharpen it further.

## A dual certificate brackets the continuum optimum

Even if monotonicity is dropped and only the marginal upper bounds A(u)≤u and A(v)≤v are imposed, the coefficient (1) is **at least 0.344139900789**. Thus the explicit construction is within 0.000325 of the best possible coefficient of this entire transportation scheme. This is not a lower bound for general discrete shields or for optimal refresh designs.

Take any nonnegative row multipliers λ(u) and use the same multipliers on columns. Then every feasible saving is at most

    2∫_0^1 u λ(u) du + ∬ Φ(λ(u)+λ(v)) du dv,
    Φ(s)=max_(0≤x≤3/4) [x−1+√(1−x)−s x].

For s≥1/2 the maximum is zero, attained at x=0; for 0≤s≤1/2 it is −s+1/[4(1−s)], by taking √(1−x)=1/[2(1−s)]. Use piecewise constant multipliers equal on each grid interval to the mean of its two listed node multipliers. With D=2K and m_i=λ_i+λ_(i+1) the integer numerator of the interval multiplier, an exact upper replay at precision 10^(−12) is

    const B=10n**12n, D=2n*K, n2=400n;
    const m=l.slice(0,-1).map((x,i)=>x+l[i+1]);
    const ceil=(a,b)=>(a+b-1n)/b;
    const U1=ceil(B*m.reduce((v,x,i)=>v+x*BigInt(2*i+1),0n),D*n2);
    const U2=m.flatMap(a=>m.map(b=>a+b)).reduce((v,s)=>{
      if(2n*s>=D)return v;
      return v+ceil(B*(D*D-4n*s*(D-s)),4n*D*(D-s)*n2);
    },0n);
    if(U1!==62455307250n || U2!==93404791961n) throw [U1,U2];

Thus the saving is at most 0.155860099211 and coefficient at least 0.344139900789. The two computations use the same grid data but opposite certificates: the primal establishes a feasible discrete shield, the dual bounds what this scheme could ever save.
