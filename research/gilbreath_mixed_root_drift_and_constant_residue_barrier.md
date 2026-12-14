# Mixed roots: off-circle divisibility and the full cyclotomic drift scale

[Drift depth](https://github.com/eliottcassidy2000/math/commit/6393f0ad4e8055e53f2481d1bbb35811fc6af684) · [Positive seam for wholly cyclotomic motifs](https://github.com/eliottcassidy2000/math/commit/47861716bd8ec1241cf6908d3905bfeb526c7ead) · [Atlas: Laurent control and integer marks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/two-contact-inverse-motif-covering-and-pair-repair.md).

Let B be a binary motif polynomial with constant term 1. Assume every zero on the unit circle is a root of unity, but allow other zeros. Factor B=HC, with C the product of the cyclotomic factors, with multiplicities, and H having no circle zeros. Put b=H(1), h=B(1). Define density excess e(m)=inf mean(x)−m/h among periodic nonnegative integer x with B(T)x≥m, where T is the shift. All statements below hold for fixed B as m grows.

1. If b does not divide m, e(m) is bounded above and below by strictly positive constants depending only on B.
2. Otherwise put r=m/b, fix a common root period L for C, and let D_k=gcd(C,(z^L−1)^k). Let j be the first k−1 such that C(1) divides r D_k(1). If j>0, e(m)=Θ_B(m^(-1/j)).
3. If j=0, e(m)=0 for all sufficiently large m in the corresponding residues. At all m, exact counting is equivalent to a periodic nonnegative integer solution of C(T)x=m/b; this additionally requires b|m. The small exceptions are governed by nonnegativity, not by the inverse tail.

## A local integral filter separates the two obstructions

Let s=B(T)x−m≥0 and u=C(T)x, an integer tape even if C has negative coefficients. The Laurent inverse K of H is absolutely summable with exponential tails by Cauchy's coefficient formula on an annulus around the circle. Consequently
```
u − m/b = K*s,
h e(x)=mean s.
```
The convolution is applied periodically (equivalently periodize K). When b∤m, every coordinate of the left side has absolute value ≥dist(m/b,Z)≥1/b. Averaging and using the triangle inequality proves e(x)≥1/(b h ||K||₁). The constant schedule ceil(m/h) supplies the uniform upper bound. Exact saturation always forces s=0 and so u=m/b, giving the equivalence above.

Now take b|m and j>0. Cap marks at m, which cannot destroy an original B-constraint because its coefficients are 0 or 1. For a lower bound it suffices to consider this cheaper capped schedule, with ||s||∞≤hm. An interval of zero slack, trimmed by O_B(log(m+2)) at each end, has |u−r|<1 by the tail estimate and hence u=r there exactly. The recurrence C(T)x=r now holds throughout the trimmed interval. Extend its initial state to an integral bi-infinite solution using the monic and unit constant coefficients of C. Its lanes modulo L are polynomials, at least one of degree d≥j by the integral drift test. The d-th difference at unit spacing is a nonzero integer; sampling instead at spacing t multiplies it by t^d. Since the sampled marks lie in [0,m], t^d≤2^d m. Thus any original zero-slack run has length O_B(m^(1/j)+log(m+2)), which is O_B(m^(1/j)). Every positive slack is an integer, forcing the stated lower bound on the periodic mean.

## The same positive seam works with off-circle factors in the multiplier

For j>0 use D=D_(j+1), E=B/D. Since B is strictly positive on the nonnegative real axis and D has no nonnegative real roots, E>0 there. It is monic with positive constant term, so its homogenization is strictly positive on the closed positive unit simplex. The positive-multiplier argument in the linked seam proof applies unchanged: Q=(a+z)^t with a=D(1), t large, gives coefficientwise nonnegative EQ and Q(1) coprime to D(1). This positivity does not require E to be cyclotomic.

Set r'=m/E(1), an integer by the depth test. Take N≡1 mod L and choose 0≤c<D(1) so r'N+cQ(1) is divisible by D(1). The image lattice for multiplication by D modulo z^N−1 is precisely those vectors whose sum is divisible by D(1), by the same resultant argument as in the linked proof. Solve D x=r'·1+cQ integrally on the period; the resulting B slack is cEQ. Only D is inverted. Its greatest root multiplicity is at most j+1, so Fourier inversion gives O_B(N^j) excursion from the mean: a multiplicity t≥2 costs O_B(N^(t−1)), and simple roots cost O_B(log N). Taking N of order m^(1/j) with a small enough constant gives nonnegative x and excess O_B(m^(-1/j)). When j=0, an integral bi-infinite solution of D_1(T)x=m/E(1) has period dividing L because (z−1)D_1 divides z^L−1. For each qualifying residue modulo h, add uniform layers to a fixed such signed solution until it is nonnegative.

## Binary example and integer replay

Take H=1+z+z³ and C=(1+z⁵)(1+z¹⁵)(1+z⁴⁵). H has no circle zero: three unit vectors summing to zero must be spaced by thirds, so both z and z³ would have to be distinct nontrivial cube roots, which is impossible. The C exponents are distinct multiples of 5, so multiplying by H gives 24 distinct taps. The only cyclotomic factor with value greater than one at 1 is Φ₂, with multiplicity three. The four regimes are constant-order if 3∤m, inverse-square-root if m/3 is odd, inverse-linear if m/3≡2 mod 4, and eventually zero when 12|m. In this example R=B/D has positive coefficients for either positive drift depth, so one can use Q=1. The following replay verifies 5,424 marks and slacks through the two positive depths on four exact cyclic inverses.

```js
let cells=0, maxSlack=0, samples=[];
for(const N of [91,181,271,361]) for(const residue of [3,6,9,15,18,21]){
 const m=24*N*N+residue, j=residue%2?2:1, drop=2-j;
 const d0=2**(j+1), r=m/(3*2**drop), c=(d0-(r*N)%d0)%d0;
 const add=(x,a)=>x.map((v,i)=>v+x[(i+a)%N]);
 const undo=(x,a)=>x.map((v,i)=>{let s=0;for(let t=0;t<N;t++)s+=(-1)**t*x[(i+t*a)%N];return s;});
 let rhs=Array(N).fill(r);rhs[0]+=c;
 let y=[5,15,45].reduce((x,a)=>undo(x,a),rhs);
 if(drop)y=add(y,1);
 if(y.some(v=>v%8||v<0))throw Error('integer nonnegative inverse');
 const x=y.map(v=>v/8);
 const bx=[5,15,45].reduce((z,a)=>add(z,a),x);
 const slack=bx.map((v,i)=>v+bx[(i+1)%N]+bx[(i+3)%N]-m);
 if(slack.some(v=>v<0)||slack.reduce((s,v)=>s+v,0)!==3*2**drop*c)throw Error('wrong seam');
 cells+=N;maxSlack=Math.max(maxSlack,slack.reduce((s,v)=>s+v,0));
 samples.push(Math.max(...x)-Math.min(...x));
}
console.log(cells,maxSlack,samples.slice(0,6));
```

This concerns binary-stencil raw sampling, not a theorem about actual prime-gap sparsity. Unit-circle algebraic zeros which are not roots of unity are outside the argument.
