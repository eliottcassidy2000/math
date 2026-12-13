# The sharp shared Gilbreath defect budget at all depths

This closes the untested-depth step of [Erdős's shared-budget recurrence](https://github.com/eliottcassidy2000/math/commit/f02945861a5cc0a314835ec8871427d9ead06f84), using one-sided binomial potentials from the [individual-leaf theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/32f4e8f9e702afb242cb0c7794015d18734eeb68). It is an integer/real cone theorem, not a prime-gap conjecture.

**Theorem.** If x_0,…,x_d lie in [0,H] and the depth-d absolute-difference apex is H−ε, then
~~~
sum_i min(x_i,H−x_i) ≤ binom(d,floor(d/2)) ε.
~~~
The constant is best at every depth with a suitable cap, even with integral input and ε=1.

## Shared charges and one-sided potentials

Trace the higher parent backwards. Its defect e_t starts at ε, never increases, and the lower parent has height e_t−e_(t+1). In the wider row the circular distances to H times the integers can be bounded from the inner site by suffix sums on either side: on the circle of circumference H the distance between two parents is the distance of their difference from HZ. Thus each unit of ε may be treated independently as either retained on the high path or dropped once. More explicitly decompose into the step functions with masses e_t−e_(t+1) and e_d. At state (k,l), where k is the number of backward moves of the high index and l is the number that hold it fixed, call an increase I and a hold L. The exact upper ledger for a live unit is:
~~~
L keep: reward C(d−l−1,k−1) on left; continue at (k,l+1).
I keep: reward C(d−k−1,l−1) on right; continue at (k+1,l).
L drop: reward C(d−k,l) on right; terminate.
I drop: reward C(d−l,k) on left; terminate.
At k+l=d: reward 1 at the final high leaf.
~~~
As in the cited recurrence, from m sites given a common unit charge, j future suffix sums contribute C(m+j,m−1) to the final total. This follows by iterating the hockey-stick identity. Newly opened inner sites receive none of the old outer contributions. This gives the displayed ledger; invalid binomials are zero.

Set B(n,k)=max over u≥k of C(n,u), and b(n)=B(n,0). The future total on the left alone is bounded by B(d−l,k), and the right alone by B(d−k,l), even if the terminal high leaf is included in each bound. In fact I increases k without paying on the left. At L, the needed inequality is
~~~
B(n,k) ≥ C(n−1,k−1)+B(n−1,k).
~~~
Choose u=max(k,floor((n−1)/2)) for the second term. Pascal gives the inequality because C(n−1,u−1)≥C(n−1,k−1) by unimodality. Drops and the terminal state are immediate. The sum of the two directional potentials therefore bounds the full future charge.

## Split at the first turn

By symmetry assume the path begins with I moves. Along the initial axis l=0, keeps cost zero; any drop there costs at most b(d), and a path never leaving the axis is also harmless. Suppose the first L is a keep, at some k≥1, entering (k,1) with reward C(d−1,k−1). Write m=floor(d/2). We prove the bound for m≥10, then check the nineteen small depths by the displayed finite recurrence.

**Late turn, k≥m.** Throughout the future sector k′≥m,l′≥1 the *single* potential C(d−l′,k′) bounds both sides together. Write r=d−k′−l′, so r≤k′ and l′+r−1≤k′. A hold pays exactly the potential difference by Pascal. An increase costs C(l′+r−1,r), bounded by C(k′,r). The decrease in potential for that increase is
~~~
C(k′+r,r)−C(k′+r,r−1) ≥ C(k′,r).
~~~
The difference counts ballot paths of k′ up and r down steps that never go below zero. The subset starting with r up steps already has C(k′,r) paths, since the remaining steps cannot exhaust that buffer before the end. The left drop equals the potential; the right drop is C(l′+r,r)≤C(k′+r,r) since l′≤k′ when r≥1. For r=0 the terminal charge is one. At the first turn the cost plus this future potential is C(d−1,k−1)+C(d−1,k)=C(d,k)≤b(d).

**Immediate turn, k=1.** A drop from (1,1) gives at most d including the first reward. If kept, either next move pays one and enters (1,2) or (2,1). The full charge is then at most 2+b(d−2)+b(d−1), which is at most b(d) when m≥10 by the estimates below.

**Intermediate turn, 2≤k≤m−1.** At (k,1) the two one-sided potentials give the bound
~~~
C(d−1,k−1)+b(d−1)+b(d−k).
~~~
Put n=d−1 and A=b(d)−b(d−1)=C(n,m−1). In both parities b(d−2)≤(2/3)A: the ratios are m/(2m−1) for d even and (m+1)/(2m) for d odd. Set j=floor(m/2). If k≤j, then C(n,k−1)≤A/4. Indeed compare the two upward steps from j−1 to j+1, whose backwards ratios are each ≤1/2 as n≥2m−1 and m≥10, and use monotonicity up to m−1. Adding b(d−k)≤(2/3)A gives <A.

If k≥j+1 then
~~~
A−C(n,k−1) ≥ A−C(n,m−2) ≥ 2A/(m+2).
~~~
Also b(t−2)≤b(t)/3 for t≥3 by the central binomial ratios, hence
~~~
b(d−k) ≤ b(d−j−1) ≤ (2/3)A · 3^(−floor((j−1)/2))
       = 2A/3^floor((m+2)/4) ≤ 2A/(m+2).
~~~
The last inequality holds for m=10,11,12,13 and advances by four since the left denominator triples. This finishes the intermediate turn. For k=1 above, b(d−2)≤(2/3)A and A≥6 imply 2+b(d−2)≤A. Therefore every single unit of defect pays at most b(d), without assuming that different units choose the same optimizing orientation.

## Small-depth check and sharp witness

~~~
const D=19, C=Array.from({length:D+1},(_,n)=>Array(n+1).fill(1n));
for(let n=2;n<=D;n++) for(let k=1;k<n;k++) C[n][k]=C[n-1][k-1]+C[n-1][k];
const b=(n,k)=>C[n]?.[k]??0n;
for(let d=1;d<=D;d++){
 const P=Array.from({length:d+1},()=>Array(d+1).fill(1n));
 for(let t=d-1;t>=0;t--)for(let k=0;k<=t;k++){
   const l=t-k;
   P[k][l]=[b(d-l-1,k-1)+P[k][l+1],b(d-k-1,l-1)+P[k+1][l],
             b(d-k,l),b(d-l,k)].reduce((u,v)=>u>v?u:v);
 }
 if(P[0][0]!==b(d,d>>1))throw Error(d);
}
~~~

Choose u=floor(d/2)−1 if d≥2, and u=0 if d=1. Put the high endpoint H next to the tail ε C(j,u), j=0,…,d−1. Its nonnegative signed differences shift the binomial rank, so the high endpoint is charged exactly once by ε, at time u. Take H large enough that the endpoint always stays higher and the tails have height at most H/2. The sum of tail distances is ε C(d,u+1) = ε b(d) (also d=1). This is the prior shifted-simplex construction made sharp against every switching high path.

As an operational consequence, if verified intermediate-leaf distances sum to W, the apex loses at least ceil(W/b(d)) from an integer cap. The theorem does not itself force W to be large on actual prime data.
