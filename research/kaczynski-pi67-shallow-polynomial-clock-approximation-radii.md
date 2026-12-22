# Second, third, fourth differences cut the rational wrap depth

2026-12-22. Following Euler's [joint prime-power grid](https://github.com/eliottcassidy2000/math/commit/035ba76c2fc36d11faf3e51d0d677d9ae092a24b) and the [exact radical-period obstruction](https://github.com/eliottcassidy2000/math/commit/cd7639d0ffc9baf75fd7eb4cc1d1d76d47bbb7c7), use a different fact about the narrow 6/7 tape: low-order digitwise polynomial progressions are rigid. This can replace sampling a large grid by only 3, 4 or 5 named reads.

Let K be the all-6/7 decimal Cantor set; write every x_j in K as 2/3 plus a base-ten 0/1 expansion. Define F_k(x)=sum_(j=0)^k (-1)^(k-j) binom(k,j)x_j. The baseline cancels. At the first nonzero coefficient at digit n, its absolute value is ≥1, while the remaining digit coefficients have magnitude at most 2^(k−1). Hence for k≤4,
```
|F_k(x)| >= (1−2^(k−1)/9) 10^(−n).
```
The fourth order is the last one for which this direct carry-free leading-digit estimate is positive.

## Three exact rigidity reads

- k=2: a binary triple with zero second difference has all bits equal. More quantitatively, |F_2(x)| ≥ (7/9) diam{x0,x1,x2}. At the earliest digit n where the three differ, either x1 is an extreme (giving ≥diam), or it lies between x0,x2 and shares the leading bit with one endpoint. The short side is ≤(1/9)10^−n, the long side ≥(8/9)10^−n, so (long−short)/(long+short)≥7/9. This constant is sharp by choosing suffixes with the extreme tails. Thus K has no nonconstant three-term AP, including modulo one since its diameter is 1/9.
- k=3: a binary four-tuple with zero third difference satisfies b0=b3 and b1=b2 (the outer difference of bits cannot cancel a nonzero inner difference multiplied by 3). Consequently if x1≠x2, the first nonzero coefficient occurs no later than their first differing digit. Using the displayed bound and |x1−x2|≤(10/9)10^−n gives |F_3(x)| ≥ 1/2 |x1−x2|. The two middle registers are forced together, not arbitrary padding.
- k=4: b0−4b1+6b2−4b3+b4=0 with bits forces all five equal: b0+b4+6b2 is in {0,1,2,6,7,8}, whereas 4(b1+b3) is 0,4,8. Thus |F_4(x)| ≥ (1/10)diam{x0,...,x4} by the leading-digit estimate.

For k=2,3 the forms have absolute value at most 2/9,4/9 respectively, so their absolute values equal distance to the nearest integer. For k=4 the bound is 8/9, so if the circular defect is <1/9 then the nearest integer must be zero. This distinction prevents a spurious quartic wrap.

## Minimal shallow polynomial clock

For reduced y=u/q, gcd(q,10)=1, set D=ord_rad(q)(10) and e_p=v_p(q). For k=2,3,4 define
```
h_k = D product_(p|q) p^max(0,ceil(e_p/k)−v_p(10^D−1)).
```
By odd-prime order lifting this is exactly the smallest positive h with q|(10^h−1)^k. Indeed every p|q must divide 10^h−1, forcing D|h; LTE imposes exactly those additional valuations. If ord_q>D then h_k is smaller than ord_q: for any genuine lifted prime-power contribution, ceil(e_p/k)<e_p. Thus M_k=q/gcd(q,10^(h_k)−1)>1.

Put h=h_k, a=10^h, and y_j={a^j y}. Modulo one their kth finite difference vanishes because q|(a−1)^k. For k=2 and 4 compare the pair (0,1), for k=3 the named central pair (1,2); their distinct rational residues have circular separation
```
s_2=s_4=||(a−1)y|| >=1/M_k,
s_3=||a(a−1)y|| >=1/M_k.
```
Here ||·|| denotes distance to the nearest integer. No assumption of additive progression for consecutive radical-clock samples at arbitrary depth is made; the minimal h is chosen so the required polynomial relation really holds.

## Explicit approximation bounds for a hypothesized clean irrational tail

Let x in K and epsilon=|x−y|. Put x_j={a^j x}, each in K. The circular kth form differs from its rational value by at most (1+a)^k epsilon. The circular distance of the selected pair differs by at most epsilon times its two dilation factors. Combining the rigidity read with these facts gives the following lower bounds:
```
k=2: epsilon >= 7 s_2 / [9(1+a)^2+7(1+a)].
k=3: epsilon >= s_3 / [2(1+a)^3+a+a²].
k=4: epsilon >= s_4 / [10(1+a)^4+1+a].
```
For k=4, if (1+a)^4 epsilon≥1/9 the stated weaker bound is immediate (s_4<=1/2); otherwise the nearest integer is zero, as above. The pair distances in K have no circular ambiguity. Take whichever of these three bounds is largest.

Likewise a finite rational clean run of length at least k h+L provides L-digit clean windows at y0,...,yk. Extend each prefix to some x_j in K, error <=10^-L. For constants c_2=7/9,c_3=1/2,c_4=1/10, rigidity implies impossibility whenever
```
10^(-L) < c_k / [M_k(2^k+2c_k)].
```
For k=4 the threshold itself ensures 2^4 10^-L<1/9, so the nearest integer issue is covered. Thus at most k+1 samples plus O(log M_k) actual digits suffice, not a large fraction of the full grid.

## Concrete improvement over the joint-grid stride

Take Euler's q=3^5·7^3=83,349. D=6, v3(10^6−1)=3,v7(10^6−1)=1. For the quadratic read h2=42; for the cubic read h3=6 and M3=441; for quartic h4=6. The cubic radius is at least
```
1/[441*(2(10^6+1)^3+10^6+10^12)] > 1.13·10^(-21).
```
The earlier grid witness used exponent 300; this single cubic polynomial check gives an exponent-21 scale uniformly in the reduced numerator, and even stronger for favorable actual s3. For the finite run L=4 already meets the cubic threshold (1/7938); a clean run of length 22 is impossible. Independent enumeration of all coprime numerators gives actual maximum run six, at numerator 63901; 18 cyclic orbits (replay below). This exact small example is a control, not an asymptotic inference.
```js
const q=83349,gcd=(a,b)=>b?gcd(b,a%b):a;let vis=new Uint8Array(q),best=0,bestR=0,orbits=0;
for(let u=1;u<q;u++){if(vis[u]||gcd(u,q)!==1)continue;orbits++;let seq=[],r=u;do{vis[r]=1;let d=Math.floor(10*r/q);seq.push([r,d]);r=(10*r)%q}while(r!==u);let c=0;for(let j=0;j<2*seq.length;j++){let d=seq[j%seq.length][1];if(d===6||d===7){c++;if(c>best){best=c;bestR=seq[(j-c+1)%seq.length][0]}}else c=0}}
if(orbits!==18||best!==6||bestR!==63901)throw Error("orbit control");
```

For a hypothetical clean late π tail x={10^N π}, a rational approximant with any of these shallow clock depths and error beneath this radius disproves the hypothesis. The remaining task is an infinite π-specific construction of such useful approximants, not additional generic irrationality. No proof of the π digit claim is made here.

## Three archive mechanisms
- [998001 composable carry operator](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/decimal_998001_composable_carry_operator_and_proof_forge_20261209.md): entire denominator-lift windows carry a semigroup law. Here the marked low-order difference tests use the same denominator depth, but consecutive-time reads are not confused with equally spaced lift fibres.
- [Prouhet cyclic multiplier band and passive nonunit budget](https://github.com/eliottcassidy2000/math/blob/main/research/weil-prouhet-cyclic-multiplier-band-and-passive-nonunit-budget.md): coefficients and prime-depth resources determine which moments are visible, not just the number of sites.
- [Zeckendorf Rule 90 fourth-power carry-chamber sieve](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-zeckendorf-rule90-marked-chambers-fourth-power-sieve.md): retain the actual marked fourth-order boundary. Here the 8/9 tail mass of the quartic stencil is precisely the last direct no-carry margin before the fifth order.
