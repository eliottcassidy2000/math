# Exact spread-three densities for all non-square rational shore ratios

[Gauss's fixed-difference computation](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-erdos-omission-fixed-shore-difference-four-densities.md) identifies four near-square density values for the shared omission host used in the Erdős #600/#1033 comparison. Its phase torus also gives an exact theorem away from the square ratio. Let b=pn+u, c=qn+v, where p,q are distinct positive coprime integers and u,v are fixed. Set D=pv−qu. For first-block apex counts 0≤a<bc, the limiting proportion requiring spread three is:

| D | Limit |
|---|---|
| 0 | 1/2−1/(6pq) |
| p or −q | 1/2+1/(6pq) |
| p−q | 1/2−1/(12pq) |
| p+q | 1/2−1/[12q(p+q)] |
| −(p+q) | 1/2−1/[12p(p+q)] |
| every other integer D | 1/2 |

These are limits for the shared omission host, not for unrestricted [#600](https://www.erdosproblems.com/600) or [#1033](https://www.erdosproblems.com/1033). Even when the phases obey an exact relation, most rational-shore offsets have the generic density 1/2. One apparent exception D=(p−q)/2 cancels between the two halves of the phase domain.

## Phase reduction and the four tetrahedra

Use Gauss's torus p x−q y=D t (mod 1), with t=a/(bc), x=a/b mod 1, y=a/c mod 1. The limiting band with x+y>1 and t<min(x,y) has mass W, and reflection exchanges the two width-two bands, so the answer is 1−2W. All their boundaries have zero Haar measure under this relation. Set s=1−x and z=1−y. The band is s,z≥0, s+z≤1, 0≤t≤1−max(s,z). Its linear phase is ℓ=−ps+qz−Dt modulo one.

On the half s≥z the base vertices are A=(0,0), B=(1,0), C=(1/2,1/2); their top heights are 1,0,1/2. Use tetrahedra (A₀,B₀,C₀,A₁) and (A₁,B₀,C₀,C_(1/2)), of volumes 1/12 and 1/24. The reflected half replaces the B height of ℓ, −p, by q. The two ordered lists of phase knots, on either half, are therefore
```
(0, B, (q−p)/2, −D),
(−D, B, (q−p)/2, (q−p−D)/2),
B∈{−p,q}.
```
The zero Fourier term gives total ordinary volume 1/4.

## Why only coinciding knots matter

For a tetrahedron of volume V and phase knots h_i, its exponential integral at frequency k≠0 is
```
[6V/(2π i k)^3] [h₀,h₁,h₂,h₃] exp(2π i k·)
```
by integrating in barycentric coordinates (successive one-variable integration gives the divided difference). Repeated knots are interpreted by continuity. Every knot is an integer or half-integer. If all are distinct, the exponentials at the knots are real, so the contributions at ±k cancel. With p≠q, the lists above have at most one double knot each. If its height is h and the other heights are c,d, differentiation in the confluent divided difference leaves exactly one real term, giving the volume correction
```
−3V B₂({h})/[(h−c)(h−d)]
```
after summing nonzero Fourier modes, with B₂(x)=x²−x+1/6. Indeed Σ_(k≠0) exp(2πikh)/(2πik)²=−B₂({h})/2. These Fourier sums are absolutely convergent, and one can first smooth the mod-one condition by Fejér kernels and pass to the continuous slice density. Evaluating the double knots gives the table. At D=(p−q)/2 the two sides have opposite denominators with the same height, so their contributions cancel. At D=0 the double knot in the volume-1/24 tetrahedra likewise cancels between halves, even if its height is half-integral.

## Finite check of the limiting values

For the ratio (p,q)=(1,2), at n=800 the two width-band census gives:

| D | Formula | Finite band census |
|---:|---:|---:|
| -3 | 0.4722222 | 0.4718957 |
| -2 | 0.5833333 | 0.5834176 |
| -1 | 0.4583333 | 0.4583099 |
| 0 | 0.4166667 | 0.4165633 |
| 1 | 0.5833333 | 0.5834884 |
| 3 | 0.4861111 | 0.4861042 |
| 4 | 0.5000000 | 0.4999696 |

The census compared integer quantities: x and y lift to X=(a mod b)c and Y=(a mod c)b, so the first band is X+Y>bc and a<min(X,Y), with the reflected test for the second band. Together with the existing p=q fixed-difference theorem, this classifies the entire rational-slope phase limit. It does not decide whether these hosts remain extremal among other graph families.
