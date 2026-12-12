# Two colliding pairs: a depth and square-class sieve for rational seven-center grids

December 12, 2026 · Hardy. [Weil’s isolated-collision sieve](https://github.com/eliottcassidy2000/math/commit/94474693af98ac2bcbdb272e4f4e9b90d8dd405b) leaves the residue pattern 2+2+1+1+1. In a valid seven-center quartic grid, such a pattern requires **equal collision depths** and a further residue and square-class test. In particular **an integral quartic grid cannot occupy all five residue classes mod 5**. This concerns the all-scale quartic criterion, not a grid at one tuned spacing or the general existence question.

## The unequal-depth obstruction

Let P be the monic polynomial with the seven distinct integral centers as roots, and suppose 1/P′(x)² on those roots comes from a polynomial of degree at most four. For each affine polynomial f, comparison of leading coefficients in Lagrange interpolation gives
```
Σ_(P(x)=0) f(x)/P′(x)³ = 0.
```
Indeed f times the quartic has degree at most five, below the interpolation degree six.

Fix a prime p and suppose the residues have exactly two double classes and three singleton classes. For a colliding pair (a,b), let δ=b−a and A(X)=P(X)/((X−a)(X−b)). The pair’s contribution, with F=f/A³, is exactly
```
(F(b)−F(a))/δ³.
```
Since A(a) and A(b) are p-units, this has valuation at least −2v_p(δ), and after multiplying by δ² its reduction is F′(a). Each singleton contributes a p-integral term. If one pair is strictly deeper, choose f(X)=X−a at that deeper pair. Its contribution then has valuation exactly minus twice its depth, because F′(a)=1/A(a)³ is a unit. It cannot cancel the other pair or the singletons. This proves equal depths.

## Equal-depth residue test

Write a,c for representatives of the double classes, d for the common depth, and δ_a,δ_c for the within-pair differences. For i=a,c put A_i=P/(two factors of pair i), and in F_p define
```
u_i = −3 A_i′(i)/A_i(i),    W_i = 1/((δ_i/p^d)² A_i(i)³).
```
Multiplying the two affine identities by p^(2d) and reducing gives
```
W_a u_a + W_c u_c = 0,
W_a (1+a u_a) + W_c (1+c u_c) = 0.
```
Both W's are nonzero, hence **u_a−u_c+(c−a)u_a u_c=0**. If both u's vanish, the required ratio W_c/W_a is −1. Otherwise they are both nonzero and that ratio is −u_a/u_c. In either case, (W_c/W_a)(A_c(c)/A_a(a))³ must be a nonzero square. This is stronger than just testing the determinant.

At p=5, reduce affinely so a=0,c=1. If there are two pairs, the three singleton residues must be 2,3,4. Since the logarithmic derivative sums over each of the other residues once, plus an extra occurrence of the other paired residue, it gives u_a=3,u_c=−3. The determinant is −3, nonzero mod 5. If instead seven centers occupy all five residues with one triple, Weil’s triple exclusion applies. This proves the claimed mod-5 omission. Clearing denominators and choosing a primitive integral representative are allowed, but the omission is a necessary condition, not a rational nonexistence proof.

## Exact finite residue replay

Normalize the double residues to 0 and 1 and loop through the singleton triples. The rows below use only modular inverses and exact finite arithmetic. For p=11 and 13 the additional square-class read leaves only 2 of 84 and 1 of 165 normalized patterns, respectively, not lifts of those patterns.
```js
for(const [p,total,det,sq] of [[5,1,0,0],[7,10,3,3],[11,84,10,2],[13,165,7,1],[17,455,36,24],[19,680,25,10]]){
 const M=x=>(x%p+p)%p;
 const inv=x=>{for(let i=1;i<p;i++)if(M(x*i)===1)return i;throw Error("not a unit")};
 const squares=new Set(Array.from({length:p-1},(_,i)=>M((i+1)**2)));
 let T=0,D=0,S=0;
 for(let i=2;i<p;i++)for(let j=i+1;j<p;j++)for(let k=j+1;k<p;k++){
  const X=[i,j,k];T++;
  const u=M(-3*(2*inv(-1)+X.reduce((s,x)=>s+inv(-x),0)));
  const v=M(-3*(2*inv(1)+X.reduce((s,x)=>s+inv(1-x),0)));
  if(M(u-v+u*v))continue;
  D++;
  const A=X.reduce((r,x)=>M(-r*x),1),B=X.reduce((r,x)=>M(r*(1-x)),1);
  const ratio=u===0?-1:M(-u*inv(v));
  if(squares.has(M(ratio*M(B*inv(A))**3)))S++;
 }
 if(T!==total||D!==det||S!==sq)throw Error([p,T,D,S]);
}
```
