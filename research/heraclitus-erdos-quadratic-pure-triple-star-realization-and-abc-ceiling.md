# The pure-triple star signature exists over Q, but has an abc ceiling of 13/8

2026-12-22. Resolves one of the two remaining **formal** saturation alternatives in [Riemann's quadratic sign-graph obstruction](https://github.com/eliottcassidy2000/math/blob/79c4f734ca5e30d858d5e2ed2b413639e81c7a2c/research/riemann-erdos-five-site-quadratic-saturation-sign-graph-obstruction.md): the star EXISTS over the rationals. The matching is not settled here. Nevertheless formal phase saturation does not imply arithmetic saturation. For this explicit star carrier, ordinary abc gives an upper exponent 13/8 even allowing all external scalar choices; this is a separate family from [Shannon's unconditional sharp conic ceiling](https://github.com/eliottcassidy2000/math/commit/cb21165b5eb75e9f6e7351d74f6a749d2decf284). No lower exponent 5/3 is claimed.

## 1. Explicit star and the norm that produced it

For variables A,B set H=A²+3B², L=2AB and the four rational binary quadratics
    F1=L-H, F2=L, F3=L+H, F4=A²-3B².
Write R1=(A-B)(A-3B), R2=(A+B)(A+3B), and G=H·AB·R1·R2. Then the six differences of their squares are EXACTLY

    D12 = H R1
    D13 = -8 AB H
    D14 = -4 AB R1
    D23 = -H R2
    D24 = -R1 R2
    D34 = 4 AB R2.

The four quadratic phase factors H,AB,R1,R2 have disjoint projective roots over C. Each has degree two and supports exactly a triple, with no quartet. At H=0 the three values F1,F2,F3 literally agree at BOTH roots, giving all three repeated relative signs. At AB=0 the triple is 134, with F1=-F3 at both phases and the F4 sign changing. At R1=0 it is 124 with F1=-F2 twice and switching F4, and at R2=0 it is 234 with F2=-F3 twice and switching F4. Thus the repeated-pair graph is exactly K1,3 on the four dual faces, not a matching or a disguised quartet. It exhausts all 24 pair degrees with triple rewards, giving the formal 5/3 budget.

The discovery is via a trace-zero quadratic pencil rather than brute sign search. Normalize the three equal-sign forms as F,F+H,F+2H. Set u=F/H and z=F4/H. At the other three fibers u=-1/2,-1,-3/2, the values of z must be opposite signs on the two sheets, with squares 1/4,1,1/4 respectively. Interpolating gives z²=1-3(u+1)². This conic has a rational point, hence use u+1=2AB/H, z=(A²-3B²)/H. This gives the displayed four forms. Geometry is therefore not the remaining obstruction in this star.

All F_i are pairwise coprime as homogeneous forms: F1,F2,F3 only share a zero if L=H=0, impossible; at F4=0, A²=3B² gives H=6B² and L=±2sqrt(3)B², so none of the first three vanish. Consequently at primitive integer (A,B), their pair gcds are bounded by fixed resultants, and no two |F_i| can simultaneously be o(T²), T=max(|A|,|B|).

## 2. Integer geometry and leading ledger

Let b_i=F_i², P=product b_i, sites 0,P/b_i and external scalar g positive. Divide the primitive global content if desired; it is bounded by fixed resultants, so it changes no exponent. Exclude vanishing forms and coincidences of squared values. The physical span is Theta(g T^12) even near one form's zero. The exact product of ten differences BEFORE scalar/primitive normalization is
    V = 128 P^6 |G|^3.
Indeed the four zero-edges and six reciprocal edges yield P^6, and the six displayed D factors contribute 128 G³. The universal local path reward of a cluster with m=3,4 is exactly one sixth of its pair-degree cost; with five it is 3/2 per common layer. Consequently after removing the common scalar the local reward is at most v_p(P)+v_p(G)/2+O_p(1), and the exceptional 2-adic constant is bounded by the explicit 128. For p>3 the bound is attained for the **untruncated** path reward: the four phase factors have disjoint p-support except for fixed resultant primes; the only possible overlap of a phase with an ordinary b_i face is p|AB, nested inside b2. Away from 2,3 this follows simply by substituting the roots of the linear factors and H into F_i. The AB triple nests in the four-root b2 ball, so it earns its half-depth without double charging. Thus no pair-only or off-path loss exists at any good prime before depth-one truncation.

Since degree P=16 and degree G=8, this explains the genuine geometric leading upper bound
    log A_5 <= 20 log T + (3/2)log g + o(log X),
formally allowing 5/3. The divisor factors in the shell bound cost only X^o(1), since all pair differences are bounded by X. This is not a lower bound: the p^1 exponents are essential.

## 3. Conditional loss: the exact arithmetic obstruction

Assume ordinary abc and use Granville's binary-form radical consequence (see [Heights and quantitative arithmetic on stacky curves, Prop. 6.1](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/heights-and-quantitative-arithmetic-on-stacky-curves/5A484D7A9F8321A733957DE259C112A8)). G is a fixed squarefree degree-eight binary form with nonzero discriminant; on primitive A,B this gives rad(G)>=T^(6-o(1)). The inequality rad(G)^2<=|G| S, where S is the exponent-ONE part of G, gives S>=T^(4-o(1)). The nested AB packet has degree just two and can absorb at most 2 log T of this simple mass. Thus the simple log mass on the nonnested phases H,R1,R2 outside 2,3 is >=(2-o(1))log T.

For any scalar g, split that nonnested simple mass into S0,S1,S2 at depths v_p(g)=0,1,>=2, using LOGS. At such a prime the three coincident sites have extra depth exactly one, the other two are separate, and neither ordinary face contributes. Actual weights are w_p(j)=1 for j<2, p^(j/2) otherwise.
- h=0: no two points coincide beyond depth1, so no reward at all (untruncated reward 1/2).
- h=1: the three inner sites at depth2 and the two outsiders at depth1 give at most exponent1 (untruncated reward2). Outside that triple the remaining deeper singleton contributions are bounded. Thus the loss is one full log-p unit, not half.
- h>=2: no truncation on this path, no loss.

Therefore the local shell upper ledger (including all exceptional primes via V and the common-scalar shift) gives
    log A_5 <= 20 log T+(3/2)log g -(1/2)S0-S1+o(log X),
    log g >= S1+2S2.
Subtract (13/8)log height=(39/2)log T+(13/8)log g+O(1). The difference is at most
    (1/2)log T-(1/8)log g-(1/2)S0-S1+o(log X)
       <= (1/2)log T-(1/4)(S0+S1+S2)+o(log X)
       <= o(log X).
Hence ordinary abc implies A_5<=X^(13/8+o(1)) for the entire star carrier, even if simple phases are selectively activated. It does NOT imply this bound for every quadratic carrier, every star signature, or arbitrary five-site offsets. Nor do we assert this particular star attains 13/8. But the rational formal full-saturation geometry is now explicit and its basic arithmetic route to 5/3 has a definite conditional obstruction.

## Three archive mechanisms

- [October tetrahedral trijection / marked star and cycle+solo](https://github.com/eliottcassidy2000/math/blob/6c661c7a6f8d246709ec215958ecf33f50f1de4f/05-knowledge/results/trijection_four_nodes_three_edges_20261020.md): distinct marked shapes with the same counts are not interchangeable. Here the dual star is physically realized with the repeated signs, not just the same total phase degrees.
- [Hall aligned quadratic trace obstruction](https://github.com/eliottcassidy2000/math/blob/69e061017420769c8ffd57c61af2b7e8d5b5471a/research/hall_aligned_curve_exact_all_quadratic_points_trace_obstruction_20261214.md): trace-zero forces a conjugation sign, not merely a norm equality. Here the same signed idea gives z²=Q(u), with opposite sheets required at the three outer fibers. No Hall rank claim transfers.
- [Petersen binary quadratic versus norm selector](https://github.com/eliottcassidy2000/math/blob/43fa11b2052bcf7faa8a6479a31c054caf4e314c/05-knowledge/results/riemann_petersen_quadratic_or_norm_selector_20261211.md): the named quadratic carrier can realize an exception outside a norm-pull template. This star similarly realizes the previously unresolved relative-sign geometry over Q without passing to an Eisenstein field.

## Exact replay
6,180 primitive signed parameter configurations, 78,236 prime-ledger checks, six factorizations, and exact discriminant identity in each configuration. Finite checks do not establish abc; the geometric result and valuation bookkeeping are unconditional.
```js
const abs=n=>n<0n?-n:n;function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}function vp(a,p){a=abs(a);let h=0;if(!a)throw Error("zero");while(a%p===0n){a/=p;h++}return h}function primes(n){n=Number(abs(n));let s=[];for(let p=2;p*p<=n;p++)if(n%p===0){s.push(p);while(n%p===0)n/=p}if(n>1)s.push(n);return s}let cases=0,checks=0,maxg=1n;for(let A0=-50;A0<=50;A0++)for(let B0=-50;B0<=50;B0++){let A=BigInt(A0),B=BigInt(B0);if(gcd(A,B)!==1n||!A||!B)continue;let H=A*A+3n*B*B,L=2n*A*B,F=[L-H,L,L+H,A*A-3n*B*B],b=F.map(x=>x*x);if(b.some(x=>!x)||new Set(b.map(String)).size!==4)continue;let phase=[H,A*B,(A-B)*(A-3n*B),(A+B)*(A+3n*B)],G=phase.reduce((x,y)=>x*y,1n),P=b.reduce((x,y)=>x*y,1n);let D=[H*phase[2],-8n*A*B*H,-4n*A*B*phase[2],-H*phase[3],-phase[2]*phase[3],4n*A*B*phase[3]],z=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){if(b[i]-b[j]!==D[z++])throw Error("factor");}let sites=[0n,...b.map(x=>P/x)],gg=sites.reduce((a,b)=>gcd(a,b),0n);if(gg>maxg)maxg=gg;let V=1n;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V*=abs(sites[i]-sites[j]);if(V!==128n*P**6n*abs(G)**3n)throw Error("V");let ps=new Set([2,3,...F.flatMap(primes),...phase.flatMap(x=>x===H?primes(x):[]),...primes(A),...primes(B),...primes(A-B),...primes(A+B),...primes(A-3n*B),...primes(A+3n*B)]);for(let p0 of ps){let p=BigInt(p0),E2=0;for(let i=0;i<5;i++){let vv=sites.filter((_,j)=>i!==j).map(x=>vp(sites[i]-x,p)).sort((a,b)=>b-a);E2=Math.max(E2,vv[1]+vv[2]+vv[3])}if(p>3n&&E2!==2*vp(P,p)+vp(G,p))throw Error([A0,B0,p0,E2,2*vp(P,p)+vp(G,p)]);checks++}cases++}return {cases,checks,maxg:String(maxg)}
```
