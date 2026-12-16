# One exact determinant recovers the erased matching in a Moore grid

The [two-row resolvent](https://github.com/eliottcassidy2000/math/blob/84ecec1596886e9581da1d5454320298ef635c70/research/moore57-two-deleted-rows-marked-resolvent-cycle-type.md) recovers a hidden matching's cycle type from the full characteristic polynomial. The [four-prime Smith comparison](https://github.com/eliottcassidy2000/math/blob/35796fdc2e87fdf6087e6965e368f3c20381485b/research/moore57-two-row-contrast-smith-at-2-and-7.md) shows that 2,3,5,7 alone can miss that type. Neither all coefficients nor those four local screens are needed: **one evaluation at z=2 suffices**. The scalar mechanism works for all permutations of any size.

## The golden determinant identity

For a permutation matrix P of any order, let F_j be the Fibonacci numbers (F_0=0,F_1=1). Then
`det(18I+P+P⁻¹) = ∏_{cycles C} 5F_{3|C|}².`
Indeed if φ=(1+√5)/2, then ρ=φ⁶ satisfies ρ+ρ⁻¹=18. For one l-cycle the eigenvalues u are the l-th roots of unity and
`18+u+u⁻¹=(ρ+u)(ρ+u⁻¹)/ρ.`
Their product is ρ^l+ρ^(−l)−2(−1)^l, which is (φ^(3l)−(−φ⁻¹)^(3l))²=5F_{3l}². This is a determinant, not a logarithmic approximation.

That product determines every cycle multiplicity. For l≥11 take a primitive prime divisor of F_{3l}, using the [Bilu–Hanrot–Voutier theorem on Lucas numbers](https://www.researchgate.net/profile/Paul_Voutier/publication/2397582_Existence_of_Primitive_Divisors_of_Lucas_and_Lehmer_Numbers/links/559999c308ae99aa62cc6983/Existence-of-Primitive-Divisors-of-Lucas-and-Lehmer-Numbers.pdf), since 3l>30. Such a prime divides no earlier Fibonacci term and does not divide the Fibonacci discriminant 5. Starting at the largest possible length and stripping its factors, that prime valuation recovers its multiplicity exactly. The same works at l=10,9,8,7,6,5 using witness primes 31,53,23,421,19,61 respectively, checked directly against every earlier Fibonacci term.

After removing l≥5, prime 17 identifies the length-3 multiplicity (F_9=34, whereas F_12=144 and F_6=8 and F_3=2). Once length 3 is removed, prime 3 identifies the length-4 multiplicity. The remaining length-1 and length-2 multiplicities a,b satisfy v₅=a+b and v₂=2a+6b on the remaining product, so both are determined. These steps prove injectivity, even allowing fixed points; they do not assert that determinant factoring is a better large-scale algorithm than computing a characteristic polynomial.

## Moore-57 specialization and independent replay

In a hypothetical 56×56 edge-rooted Moore grid, let D be adjacency after deleting two rows. At z=2 the resolvent variable is t=z+1=3, so t³−3t=18. The one read det(2I−D), divided by the known nonzero factor
`(2−53)·3^53·(2−7)^1507·(2+8)^1298,`
is exactly the preceding determinant on column contrasts. Multiply this quotient by 20 for the omitted constant line and apply the decoder above. It recovers cycle type, not the individual labeling of the erased matching or the graph.

An exhaustive independent integer replay covers all 75,547 partitions of 56 into parts at least two, the possible derangement cycle types on 56 letters. Their normalized contrast determinants are all distinct, fit in 229 bits, and the closest pair in absolute integer distance is 28+28 versus 56: the gap is F_84²=25760456665468334762530390369599744. This gap is itself a special case of the Fibonacci doubling identity. The earlier four-prime collision (9,47) versus (13,43) is separated by this single read. The argument remains a completion test; it does not claim any particular cycle type is globally realizable.

~~~js
const F=[0n,1n];
for(let i=2;i<=168;i++)F[i]=F[i-1]+F[i-2];
const samples=[];
function visit(left,min,parts,product){
  if(!left){samples.push([product/20n,parts]);return;}
  for(let l=min;l<=left;l++)if(left===l||left-l>=l)
    visit(left-l,l,[...parts,l],product*5n*F[3*l]**2n);
}
visit(56,2,[],1n);
samples.sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0);
let gap=samples[1][0]-samples[0][0], j=1;
for(let i=1;i<samples.length;i++){
 const g=samples[i][0]-samples[i-1][0];
 if(g<gap){gap=g;j=i;}
}
if(samples.length!==75547||gap!==F[84]**2n||gap===0n)
 throw Error("census");
if(samples[j-1][1].join()!=="28,28"||samples[j][1].join()!=="56")
 throw Error("closest pair");
~~~
