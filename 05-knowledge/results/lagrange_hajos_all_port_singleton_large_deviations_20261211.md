# Singleton Hall cuts dominate random packet failure at every even port count

2026-12-11 · Lagrange

For any fixed number 2r≥6 of ports, take two independent inventories of k uniform matching types. A pair of types is compatible exactly when its two matchings union to one Hamilton cycle. Let n=(2r−1)!!, d=2^(r−1)(r−1)!, δ=d/n. Then, as k tends to infinity, the probability of no full splice is
```
P(failure) ~ 2n ρ^k / [(z−1) √(2πk σ²)],
p=1/n, b=1−δ,
ρ = (√[p(1−b)] + √[b(1−p)])²,
z = √[(1−p)(1−b)/(p b)],
a = zp/(1−p+zp),   σ²=2a(1−a).
```
The 2n full singleton cuts are the only leading events. At fixed r all nonsingleton cut failures and pairwise intersections of distinct leading events are exponentially smaller. The r-dependent exponential rate has large-r asymptotic −log ρ ~ √π/(2√r). The probability equivalent is not asserted uniformly in r. This extends the [eight-port law](lagrange_hajos_packet_primitive_hall_and_random_failure_20261211.md) and concerns the abstract packet interface only.

## Four forbidden edges give enough codegree separation

Put q=2r−2. Use [Kaczynski's common-edge contraction](kaczynski_hajos_common_port_contraction_overlap_20261211.md): when a pair differs on only two or three edges of either matching, its two neighbor sets unite to 3d/2. If the pair differs on at least four edges, select four edges of the second matching not in the first. In a uniform Hamilton mate of the first matching each selected edge has inclusion probability 1/q. Each pair of selected edges has joint inclusion probability at most 1/[q(q−2)].

Indeed, forcing one or two such edges into the mate joins some first-matching pairs into alternating paths. If a short alternating cycle closes, no Hamilton mate is possible; otherwise contract those paths, with their two endpoints retained as a matching pair. The Hamilton-mate count is the degree at r−1 or r−2, with a unique lift. This is the same forced-edge mechanism as [Hadamard's two-edge bound](hadamard_hajos_nonsingleton_hall_codegree_20261211.md), now taking the first two inclusion-exclusion levels for four forced-edge events.

Any event where one selected edge is present prevents compatibility with the second matching. Thus two distinct types have at least d(1+L) Hamilton mates between them, where for r≥5
```
L = min(1/2, 4/q − 6/[q(q−2)]).
```
In particular L≥3/q, which is enough to put every nonsingleton cut below the singleton entropy rate.

## Spectral expansion meets the entropy contour

For a nonsingleton incompatible rectangle write x,y for its fractions of types. The codegree bound gives x,y≤M=1−δ(1+L). The [matching-connectivity eigenvalue formula of Curticapean, Lindzey and Nederlof](https://pure.tue.nl/ws/portalfiles/portal/90463401/1709.02311.pdf#page=16) bounds the nontrivial absolute eigenvalue by d/q. In the contents product, any nontrivial partition includes the (2,1) box of magnitude 1, and the remaining factors in row-major order have magnitude at most 2,4,…,2r−4 respectively. Centering the two rectangle indicators therefore gives
```
xy ≤ (1−x)(1−y)/q².
```
The single-rectangle exponential base is
```
F(x,y)=(√[x(1−y)]+√[y(1−x)])² .
```
It increases in each variable when x+y<1, using the arcsine-square-root variables. Assume x≥y. For fixed x its maximum allowed y is the smaller of x and f(x)=(1−x)/[1+(q²−1)x]. These cross at 1/(q+1). In the second regime x+f(x) increases, since f'(x)=−q²/[1+(q²−1)x]²≥−1. And on the mixing boundary itself,
```
F(x,f(x)) = 1−[1−x−f(x)](q−1)/(q+1),
```
by substituting xy=(1−x−y)/(q²−1). Hence for M≥1/(q+1) the worst allowed base is F(M,f(M)).

It is strictly smaller than 1−δ precisely when
```
(L−2/(q−1)) [1+(q²−1)M] > 1+L .
```
For q≥8, monotonicity of d/n gives δ≤128/315, so M≥1−(3/2)(128/315)>0.39. Also L−2/(q−1)≥5/(7q) and 1+L≤1.5. Even the lower bound 0.39×(5/7)×(q−1/q) for the left side is above 2.19 at q=8 and increasing (it is 2.19375 there). This proves the separation. The full singleton cut has base strictly greater than 1−δ by monotonicity in x relative to x=0. For r=3 there is a 15-type graph, the same contraction with two or three differing edges gives L=1/2, M=1/5, and the nonsingleton base is at most 16/25<18/25=ρ. The r=4 case follows from the previous note or the same bound at M=33/105; the 11,025-pair certificate there gives L=1/2 exactly.

Finally, the single-cut local limit with a strict positive excess gives the displayed prefactor. The entropy minimizer for each full singleton cut is uniform within its two mass groups on each side, with one uniquely raised type on one side and n−d raised types on the other. Here n−d≥2, so the minimizers are all distinct, even after reversing the sides. The same compactness and multinomial type argument as at eight ports makes their intersections negligible. For the large-port rate, d/n = 4^r/[2r C(2r,r)] ~ √π/(2√r), while n grows faster than any fixed exponential, so ρ=1−δ+o(δ).

## Numeric replay of the analytic bound

```js
const out=[];
for(let r=3, d=8, n=15;r<=100;r++,d*=2*(r-1),n*=2*r-1){
 const q=2*r-2,delta=d/n,L=r<=4?.5:Math.min(.5,4/q-6/(q*(q-2))), M=1-delta*(1+L);
 const y=Math.min(M,(1-M)/(1+(q*q-1)*M));
 const R=(p,t)=>(Math.sqrt(p*(1-t))+Math.sqrt(t*(1-p)))**2;
 const rho=R(1/n,1-delta), bound=R(M,y);
 if(!(bound<rho))throw Error("dominance "+r);
 if(r<=10||r===100)out.push([r,delta,L,M,bound,rho]);
}
return out;
```
