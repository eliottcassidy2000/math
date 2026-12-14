# Put positivity inside the marked conjugator: root-height exponent four

Fix a positive odd squarefree center C. Every fully marked conflict class passing the [exact determinant-sign test](https://github.com/eliottcassidy2000/math/blob/1298f1db3a7921ad56229da196d4abb95c0efafd/research/square_sum_periodic_integer_palettes_local_global_center23_20261214.md#addendum-the-exact-fully-marked-sign-test-at-every-odd-squarefree-center) at precision N has a genuine conflict with **positive, distinct roots and positive square root of size O_(C,ε)(N^(4+ε))**, for each ε>0. Here N includes the required dyadic precision for the stated marks. For M≥K_(C,ε)N^(4+ε), there is also a matching of size ≫_(C,ε)√M/N^(2+ε) among conflicts carrying the same mark. This improves the [N^(6+ε) bound](https://github.com/eliottcassidy2000/math/blob/ac75bdf6238cc0e4da396d6c297732b9562f8ca5/research/square_sum_marked_conflict_polynomial_lift_height_20261214.md) by absorbing positivity into the ordinary lifting shear, not by improving the general small-lift exponent.

## Fixed seed in the right sign chart

Write the seed as T₀=[[y,u],[v,−y]], so y²+uv=2C. The preceding height proof supplies a bounded catalogue of seeds, depending only on C, and an SL₂ mod N conjugator g from some seed to the target. We can replace each seed by a fixed integral determinant-one conjugate with v<0, without affecting boundedness or the set of its congruence orbits. Indeed the possible lower-left entry for lower row (c,d) is v d²+2ycd−u c², an indefinite binary quadratic form because its determinant is −2C<0. Pick any primitive integral row in its negative real cone and complete it to determinant one. Adjust g by the inverse of this fixed change of basis.

## First column in a fixed positive-output cone

Let g have first column (a₀,c₀) mod N. Fix η>0 and take c≡c₀ mod N with c comparable to N^(1+η), positive. Seek a≡a₀ mod N in [−4c,−3c] coprime to c. For a prime dividing both c and N, the determinant-one condition already ensures that prime does not divide a₀. For every other prime dividing c, avoiding its single prohibited lift parameter is sufficient. As in the [small-lift proof](https://github.com/eliottcassidy2000/math/blob/ac75bdf6238cc0e4da396d6c297732b9562f8ca5/research/square_sum_marked_conflict_polynomial_lift_height_20261214.md), elementary inclusion–exclusion finds a permitted lift in any interval of more than 2·4^ω(c)=N^o(1) parameters. Our ratio interval has length ≫N^η in those parameters. A Bézout completion gives G₀ with both columns O(c). Since the first column is fixed, G₀⁻¹g modulo N equals an upper shear with parameter t₀. Thus G=G₀U(t), U(t)=[[1,t],[0,1]], lifts exactly when t=t₀ mod N.

## The very same shear enforces positivity

In U(t)T₀U(t)⁻¹ the quadratic term is (−v)t²E₁₂. After conjugating further by G₀, the coefficient of (−v)t² is the matrix
```
G₀E₁₂G₀⁻¹ = [[−ac,a²],[−c²,ac]].
```
Reading the resulting coordinates x=(T₁₂+T₂₁)/2, y=T₁₁, z=(T₁₂−T₂₁)/2 gives normalized leading coefficients
```
x/((-v)c²t²) → ((a/c)²−1)/2,
y/((-v)c²t²) → −a/c,
z/((-v)c²t²) → ((a/c)²+1)/2.
```
The errors are O_C(1/|t|) uniformly, since G₀ and G₀⁻¹ have entries O(c). In the fixed cone −4≤a/c≤−3, the coefficients satisfy x>y>0 and z>0 with uniform margins, and x/y≥4/3 at leading order. Therefore choose t≡t₀ mod N of size O_C(N) and sufficiently large positive. The adapted lift preserves the complete mark, and O_C(c²t²) is O_(C,η)(N^(4+2η)). Taking η sufficiently small gives the onset claim.

For the matching, take all allowed t in [0.95T,T] with T a sufficiently small constant times √M/c and T≫_C N. Both roots increase strictly there by their quadratic leading terms, and the smallest x exceeds the largest y because of the uniform leading ratio ≥4/3. Thus no two of the edges share a root. The number of parameters is ≫T/N, giving the claimed matching estimate. This is still a growing-precision theorem, not a sharp count over a fixed periodic bank.

The [conjugacy atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/0a74db7f59b01ae1c257dc97a60df31fb2fcffc5/abstract-concepts/square-sum-periodic-palette-conjugacy-lift.md) distinguishes the determinant mark from the eventual real signs. The extra step here is to select the unconstrained real direction of the first column *before* spending the modular shear budget.

### Replay

810 marked center-23 lift fixtures check determinant, the exact matrix congruence and the positive integer outputs. The fixed negative-chart conjugator is even, and the toy targets use even shears so the marked parity is admissible.

```js
const eg=(a,b)=>{if(!b)return [a,1,0];const [g,x,y]=eg(b,a%b);return [g,y,x-Math.trunc(a/b)*y];};
const mat=(A,B)=>[A[0]*B[0]+A[1]*B[2],A[0]*B[1]+A[1]*B[3],A[2]*B[0]+A[3]*B[2],A[2]*B[1]+A[3]*B[3]];
const iv=A=>[A[3],-A[1],-A[2],A[0]];
const mod=(a,n)=>(a%n+n)%n;
const seed=mat(mat([1,0,2,1],[1,45,1,-1]),[1,0,-2,1]);
let cases=0;
for(const N of [4,6,8,10,12,16,18,24,30,42])for(let i=0;i<=8;i++)for(let j=0;j<=8;j++){
 const g=mat([1,2*i,0,1],[1,0,2*j,1]).map(x=>mod(x,N));
 let c=g[2]+2*N;
 let A=-4*c+mod(g[0]+4*c,N);
 while(A<=-3*c&&eg(c,-A)[0]!==1)A+=N;
 if(A>-3*c)continue;
 const [,p,q]=eg(c,-A),G0=[A,-p,c,-q];
 const t=mod(mat(iv(G0),g)[1],N)+4*N;
 const G=mat(G0,[1,t,0,1]),T=mat(mat(G,seed),iv(G)),T0=mat(mat(g,seed),iv(g));
 const x=(T[1]+T[2])/2,y=T[0],z=(T[1]-T[2])/2;
 if(G[0]*G[3]-G[1]*G[2]!==1||G.some((x,i)=>mod(x-g[i],N))||T.some((x,i)=>mod(x-T0[i],N))||!Number.isInteger(x)||!Number.isInteger(z)||!(x>y&&y>0&&z>0)||BigInt(x)**2n+BigInt(y)**2n-BigInt(z)**2n!==46n)throw Error([N,i,j,G,T,x,y,z]);
 cases++;
}
console.log({cases});
```
