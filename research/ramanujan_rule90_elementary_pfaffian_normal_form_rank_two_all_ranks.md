# The rank-two Pfaffian chart is solvable in every dimension

[Euclid's elementary mod-4 census](https://github.com/eliottcassidy2000/math/blob/578b867fcab5d4164be320279b464c18bf99855e/research/rule90_elementary_sixteen_clock_exact_finite_census_pfaffian_20261214.md) reduces the quadratic part of a zero-augmentation seed to alternating rank at most two. In the nonzero quadratic stratum **all higher equations** can be solved at once, in any dimension, by one multiplicative normal form. The remaining rank-zero stratum also has an exact count in dimension seven, using a Walsh transform on the first Pfaffian-free equation.

Work in a characteristic-two residue field F_q of an unramified coefficient ring. Use the exterior coordinates x_i induced by g_i−1 on (C₂)^d, and Γ(A)=sum of products over unordered pairs of distinct, disjoint occupied monomials, with their coefficients. The mod-4 zero-augmentation equation forces A_1=0 and Γ(A)=0. Indeed the square terms of degree at least two lift with (g_i−1)^2=−2(g_i−1), hence their diagonal terms vanish mod 4; cross terms sharing a generator vanish too. The lift can take exact augmentation zero, so no independent scalar obstruction remains. All choices of the second coefficient digit in the augmentation ideal then pass, since adding 2B changes no square mod 4.

## Complete normal form on the nonzero rank-two stratum

The elementary identities are
`Γ(A+B)=Γ(A)+Γ(B)+AB`
for positive degrees, and `Γ(BC)=0` whenever B,C have positive degree. For the second identity lift to the ordinary commutative **squarefree** polynomial algebra over the unramified integers, where squares of positive-degree elements are divisible by two. Then Γ is the square divided by two and reduced; a product square is divisible by four. The same identities show equivariance of Γ on elements of degree at least two under linear changes of generators: each basis monomial maps to a product of two or more positive-degree elements, with zero Γ, and polarization handles arbitrary sums.

The degree-four condition is the vanishing of the Pfaffians of A_2. Given a nonzero rank-two A_2, choose coordinates making it x₁x₂. On the remaining d−2 generators write the whole seed
`A=x₁x₂ U+x₁ B+x₂ C+D`,
where U has constant one, B,C have minimum degree two, and D minimum degree three. Sorting the Γ equations by which of x₁,x₂ appear gives
`Γ(D)=BD=CD=0,    UD+BC=0`.
The unit U forces D=U⁻¹BC, and that value solves all the other equations: B²=C²=0 in the residue exterior algebra, and Γ of a product of positives vanishes. Thus U,B,C are completely free in their indicated degrees; D is uniquely determined and starts at degree four.

For each nonzero rank-two quadratic part this gives exactly `q^(3·2^(d−2)−2d+1)` seeds. The number of nonzero rank-two parts is (q−1) times the number of 2-planes in F_q^d. In the binary case this is (2^d−1)(2^d−2)/6. This recovers the dimension-four, five and six counts in the nonzero quadratic strata without solving degree-by-degree.

## An exact Walsh count for dimension seven with A₂=0

When d=7 and A_2=0, the only remaining equations are Γ(A_3)=0 in degree six, and A_3 A_4=0 in degree seven. Fourier expansion over the seven coefficient equations gives the number of allowable cubics
`C_q = [q^35+(q^7−1)q^25]/q^7 = q^28+(q^7−1)q^18`.
Why the simple spectrum? GL(7,q) acts transitively on nonzero degree-six dual functionals (apply volume duality). For one such functional, read the coefficient at a fixed six-set. Its scalar quadratic is the sum of ten products of pairs of complementary cubic coefficients among the twenty triples of that six-set. Its additive-character sum is q^10 on those coefficients, since one hyperbolic pair contributes q. The other fifteen coefficients are free, giving exactly q^25. All nonzero Fourier weights have the same sum.

A nonzero cubic gives one independent linear equation on A_4 by the perfect complementary exterior pairing; the zero cubic gives none. The degrees five through seven contribute 29 free coordinates. Hence the rank-zero quadratic stratum contributes `(C_q+q−1) q^63`. Together with the rank-two form this gives the entire mod-4 seed count on the 128-slot elementary clock. Over F₂ it is
`2667·2^83 + (2^28+127·2^18+1)·2^63`
including zero. Each such seed has q^127 lifts modulo four with zero augmentation. The second term uses the Fourier transform on the **Pfaffian-free** chart, not the spectral transform on the original clock; those are different reads. This settles the first gate at that width, not subsequent comparison digits or absolute shtuka descent.

Replay exhausts the fixed rank-two chart through d=5 and evaluates the dimension-seven formula.

```js

const w=x=>{let a=0;for(;x;x&=x-1)a++;return a;};
function ds(A){let out=0n;for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)if(!(A[i]&A[j]))out^=1n<<BigInt(A[i]|A[j]);return out;}
for(let d of [3,4,5]){
 const hi=Array.from({length:1<<d},(_,x)=>x).filter(x=>w(x)>=3);
 let hit=0;
 for(let s=0;s<1<<hi.length;s++){const A=[3,...hi.filter((_,j)=>s>>j&1)];if(ds(A)===0n)hit++;}
 const p=3*2**(d-2)-2*d+1;
 if(hit!==2**p)throw Error("rank 2 count");
 console.log({d,hit});
}
let r=7n,q=2n;
const a=(q**r-1n)*(q**r-q)/((q*q-1n)*(q*q-q)),C=(q**35n+(q**7n-1n)*q**25n)/q**7n;
console.log({cubic:String(C),rankTwo:String(a*q**83n),zeroQuadratic:String((C+q-1n)*q**63n),total:String(a*q**83n+(C+q-1n)*q**63n)});

```
