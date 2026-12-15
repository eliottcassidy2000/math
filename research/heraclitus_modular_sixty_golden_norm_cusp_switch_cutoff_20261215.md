# Sixty, −1/12, and twelve golden seeds: the marked modular comparison

The [old golden-norm seed dictionary](../05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) and the [seven-sheet scale theorem](https://github.com/eliottcassidy2000/math/blob/2c5691d43c8186d5060c968bc562b454d5b02f71/research/deck-orientation-seven-sheet-sharp-stock-multiplier-sixty.md) assign different operations to the same small integers. This note separates two exact mathematical links from the analogy that stops at a marked switch.

## A finite cutoff from closing cusps

The [Bass–Serre tree calculation](https://www.math.uni-bonn.de/people/schwede/character_orbispace.pdf#page=38) uses SL₂(Z)=C₄ *_C₂ C₆. Its virtual Euler characteristic is 1/4+1/6−1/2=−1/12, which equals ζ(−1) by the [Bernoulli evaluation](https://dlmf.nist.gov/25.6). This is not the ordinary Euler characteristic of the coarse modular curve or a sum of positive integers. For p odd, the order of PSL₂(F_p) and the exponent of SL₂(F_p) both equal p(p²−1)/2. For the exponent, split semisimple eigenvalues have order dividing p−1, nonsplit ones have norm one and order dividing p+1, and the unipotent part has order p (a central minus sign adds only a factor of two). The split torus, nonsplit torus, and unipotent group realize respectively p−1,p+1,p. The lcm is p(p²−1)/2. At p=5 the exponent is 60 and the full linear group has order 120, not 60.

Reduction of SL₂(Z) mod p gives principal congruence subgroup Γ(p) of index p(p²−1). For p≥3 it is torsion-free: the only effective elliptic orders are two and three, whose standard lifts, and conjugates, have nonscalar reductions mod p. The virtual Euler characteristic therefore gives χ(Y(p))=−p(p²−1)/12 for the punctured surface. Its effective covering degree is p(p²−1)/2 and every cusp has width p, so there are (p²−1)/2 cusps. Filling them adds that number to χ:
```
2−2g(X(p)) = (p²−1)(6−p)/12.
```
This can also be seen from the [modular genus formula](https://wstein.org/books/ribet-stein/marked_up/2011-10-06-ch6.pdf#page=92). At p=5 the punctured characteristic is −10, filling twelve cusps gives 2, and p=5 is the last odd prime level with genus zero. At p=7 the genus is already three. This is a geometric cutoff; it supplies no analogous bound on Fermat-prime indices.

The deck scale 60 is specifically lcm(3,4,5) because those three periods can be forced by separate stock faces. Here the same lcm computes an exponent, which additionally equals an effective covering degree. No equivalence between the stock faces and cyclic subgroups is claimed. At the purely multiplicative level the smallest p²qr with distinct primes is also 2²·3·5=60, but that is not the golden split-prime example: these are not three split primes in Q(√5).

## Twelve seeds versus twelve cusps: one exactly missing operation

For split primes, the older seed counts for p, p³ and p²qr are 2, 4 and 12. The twelve last cases are labeled by (i,j,k) in {0,1,2}×{0,1}², and conjugation sends (i,j,k) to (2−i,1−j,1−k). The three layers have four members apiece. On the twelve X(5) cusps, label by nonzero vectors in F₅² modulo ±. The projective classes of
```
A = [2 0; 0 3],   B = [0 1; 4 0],   AB = [0 2; 2 0]
```
form a Klein four. Its action is free because the cusp stabilizer has order five. It supplies exactly three four-element layers. Match the Ferrers bit flips with this Klein four and the layer index with these orbits. This is an exact marked-set dictionary as long as one does not ask it to preserve arithmetic conjugation.

In the real regular icosahedron with coordinates obtained by cyclically permuting (0,±1,±φ), the corresponding three layers are the four vertices in each coordinate zero plane. Any orthogonal symmetry preserving the layers must be a signed permutation matrix, since it permutes those three planes. The underlying permutation must be cyclic: the two nonzero absolute values occur in a prescribed cyclic order, and any transposition reverses it. Hence no such symmetry realizes the Ferrers layer transposition. In any layer-preserving icosahedral symmetry, its layer permutation agrees with Ferrers conjugation on exactly one layer. At most four of the twelve seeds can agree under this marked comparison, and four is attainable: after the cyclic permutation is chosen, an even diagonal sign change acts transitively and commutes with the flips, so it can be adjusted to agree on that one whole layer.

The finite cusp frame exhibits a further distinction: D=diag(2,1) over F₅ permutes the three cusp layers by a transposition, but D has order four modulo ±I, not two. In fact the exact table below shows every F₅-linear map preserving the cusp layers and transposing them is nonsquare-determinant; none lifts the Ferrers involution as an involution in this chart. Independently, a nonscalar matrix with square ±I must have trace zero, by its quadratic characteristic polynomial, then determinant ∓1, a square in F₅. A scalar cannot transpose these layers. Thus the missing order-two switch is not repaired just by enlarging from determinant one to all invertible matrices on the cusp frame.

```js
const f=x=>(x%5+5)%5, v=(x,y)=>Math.min(5*f(x)+f(y),5*f(-x)+f(-y));
const layers=[[1,2,5,10],[6,9,12,13],[7,8,11,14]]; // v(x,y) encodes ±(x,y)
let swaps=0, squares=0;
for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let c=0;c<5;c++)for(let d=0;d<5;d++){
 const det=f(a*d-b*c);if(!det)continue;
 const T=z=>v(a*Math.floor(z/5)+b*(z%5),c*Math.floor(z/5)+d*(z%5));
 const p=layers.map(L=>layers.findIndex(M=>[...L].map(T).sort((x,y)=>x-y).join()===M.join()));
 if(p.includes(-1)||p.filter((x,i)=>x===i).length!==1)continue;
 swaps++;if(det===1||det===4)squares++;
 if(layers.flat().some(x=>T(T(T(T(x))))!==x)||layers.flat().every(x=>T(T(x))===x))throw p;
}
if(swaps!==48||squares)throw [swaps,squares]; // 24 distinct maps modulo ±
```

This is the boundary of the dictionary. The repeated 12 is meaningful at the level of marked positions and ordinary symmetries, but the conjugation operation forces a different model.
