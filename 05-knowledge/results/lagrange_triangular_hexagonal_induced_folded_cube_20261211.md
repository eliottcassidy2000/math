# One folded-cube embedding works for both triangular and hexagonal pair sums

2026-12-11 · Lagrange. This is an arithmetic transfer of the [square-sum folded cube](lagrange_square_sum_odd_folded_cube_shape_law_20261211.md) and its [induced construction](lagrange_square_sum_induced_odd_folded_cube_rotations_20261211.md). For each fixed odd k≥3, there are
```
 Θ_k(N (log N)^(2^(k−1)−1))
```
marked induced folded k-cubes of the common-norm form below in [1,N]. **The very same labels induce the graph both when edges mean “sum triangular” and when they mean “sum hexagonal.”** The k=5 replay is a literal 16-label Clebsch graph, with no accidental triangular edges. This is not a classification of all embeddings.

## Rotate the imbalance by a quarter of a right angle

Choose a common Gaussian norm M≡5 mod 8. Write its k Gaussian generators as (a_j+i b_j), with (a_j≡1mod4), (b_j) even, and (a_j>|b_j|). The norm condition forces (b_j≡2mod4). Put
```
 K=(M−1)/4,    d_j=a_j b_j/2,
 x_ε=(K+Σ_j ε_j d_j)/4 .
```
Here K and every d_j are odd. Flipping one sign changes the numerator by 2 mod 4; flipping two leaves it unchanged. Thus exactly one of the two sign parity classes gives integer labels. Keep that class. Two vertices keep just coordinate j precisely when they are adjacent in the folded cube. For that pair the label sum P satisfies
```
 8P+1 = M+4 ε_j d_j = (a_j+ε_j b_j)².
```
Both possible roots are positive and 3 mod 4, since (a_j>|b_j|), (a_j≡1) and (b_j≡2mod4). Therefore both are the roots (4m−1) for genuine hexagonal numbers (P=m(2m−1)), and in particular triangular. The triangular criterion is just that 8P+1 is an odd square; the hexagonal criterion imposes the extra root sign mod 4. The old square sum calculation used (a²−b²) for the imbalance, whereas this one uses (2ab), the other coordinate of the squared Gaussian generator.

## Positive arithmetic mass, with independent narrow angular windows

For every odd Gaussian ideal there is a unique generator with even imaginary part and real part 1 mod 4. This convention is multiplicative: the real part of a product is (a a'−b b'≡1mod4). The angular character now uses (e^{ihθ}) with angle modulo (2π), instead of the earlier convention modulo π. The same common-norm Hecke factorization into (q=2^{k−1}) first-order factors applies (the finite conductor can change). To restrict M to 5 mod 8, use ((1−χ_8(M))/2) on odd norms, where (χ_8=(2/cdot)). Odd represented norms are 1 or 5 mod 8. In the twisted term each first-order Hecke factor carries the norm character (χ_8∘N); it is nontrivial even at zero angular frequency, as seen at an ideal of norm 5, and nonzero angular frequency is nontrivial regardless of the finite part. Thus the twisted term has no main pole. The same smooth inversion and positivity as for the square-sum law give half the leading mass in the class 5, with independent Haar angles. Finitely many additional prime exclusions only multiply the positive main term by finite local factors.

Take the target angles in narrow boxes near the positive real axis, with small, generic normalized imbalances. Then both parity branches have positive labels and distinct vertices, and (a>|b|) strictly. The mean label is (K/4∼M/16). Restricting M to a fixed positive interval proportional to N makes all labels fall in [1,N] after the box widths and constants are chosen. This already proves the required lower order if extra edges are allowed.

## Exclude all extra triangular edges, hence also extra hexagonal edges

For a nonedge keep its odd set J of at least three agreeing coordinates. Its square test is (8P+1=M+2Σ_{j∈J}ε_j a_j b_j). Give it an odd split prime p≥29 not dividing M. In split coordinates ((u,M/u)), the product a b is a nonzero constant times (u²−M²/u²); each output has at most four preimages as u ranges over units. The [three-set sum argument](lagrange_square_sum_induced_odd_folded_cube_rotations_20261211.md#give-each-forbidden-pair-its-own-split-prime) therefore chooses three coordinate rotations making the square test a nonsquare at that prime. Use the same CRT rational rotations with even numerator parameter and odd denominator parameter there. Their real component is 1 mod 4 and imaginary component is even. Take the common denominator L odd and ≡1 mod 4 (multiply it by 3 if necessary, choosing all screen primes ≥29). Multiplication of each generator by L times its rotation preserves the real residue 1 mod 4. Since (L²≡1mod8), it preserves the norm class 5 and hence the imaginary residue 2 mod 4. The chosen archimedean targets preserve strict root positivity. At each assigned prime a final common factor (L²) is a unit square, so the planted nonsquare remains a nonsquare.

As in the square-sum version, there are finitely many source residue patterns, each has a fixed rotation bank, and L can be chosen common to all. The injective transformations, the recovered norm from the label average, and the recovered d_j from the signed coordinate averages give bounded multiplicity. For each d_j the equations a²+b²=M and a b=2d_j have at most finitely many sign/order options, so the unrestricted common-norm moment is also an upper bound of the same order. The powers of the logarithm are unchanged by the fixed norm-scale factors.

## An exact simultaneous triangular/hexagonal example

~~~js
const M=188080853285n, d=[277989521n,1175622439n,5354626559n,8319290971n,10839037739n], K=(M-1n)/4n;
const pop=x=>{let s=0;while(x){x&=x-1;s++;}return s;};
const sqrt=z=>{let a=BigInt(Math.floor(Math.sqrt(Number(z))));while(a*a<z)a++;while(a*a>z)a--;return a;};
const V=[];
for(let x=0;x<32;x++){
 const n=K+d.reduce((s,y,j)=>s+((x>>j)&1?-y:y),0n);
 if(n%4n===0n)V.push([x,n/4n]);
}
if(V.length!==16||new Set(V.map(z=>z[1])).size!==16||V.some(z=>z[1]<1n))throw Error("vertices");
for(const [a,x] of V)for(const [b,y] of V)if(a<b){
 const z=8n*(x+y)+1n,r=sqrt(z),edge=pop(a^b)===4;
 if((r*r===z)!==edge||(edge&&r%4n!==3n))throw Error([a,b]);
}
~~~
