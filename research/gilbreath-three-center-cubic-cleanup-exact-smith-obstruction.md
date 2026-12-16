# Exact Smith obstruction for cubic cleanup at three centers

The [three-slab square-root saturation theorem](https://github.com/eliottcassidy2000/math/blob/d7fad99a4d733ab075e1f53d1b4c44133b6dfcc3/research/gilbreath-three-slab-cubic-sharp-saturation.md) points out that the first-jet Vandermonde has nonunit index. Which centers need a second-jet cleanup is a finer question. Here is its exact answer in the formal integral impulse lattice (unbounded coefficients; no claim about physical slot availability).

In the degree-one through degree-three binomial basis, the columns at center a for local impulses of first and second order are
```
E1(a)=(1,a,binom(a,2)),   E2(a)=(0,1,a).
```
Let A be the set of first-jet centers and J a nonempty subset at which one also supplies a second jet. Pick any b in J. The leftover quotient is cyclic of order
```
gcd( {binom(a−b,2): a in A}, {j−b: j in J} ).
```
The order is independent of the chosen b. Equivalently the formula is an exact divisibility test on the translated third coordinate of the requested residual, since the first two coordinates are free. Translation by −b acts unimodularly in the binomial basis. At the translated origin one has both first standard basis columns. Subtract their components from each remaining column; only the stated third coordinates remain. This proves necessity and sufficiency, including the integral coefficient requirement.

If J=A, put g=gcd(a−b:a in A). The quotient order reduces to **g/gcd(g,2)**. Every odd prime power in g divides the binomial coordinates too; if g is even, a difference with minimum 2-adic valuation loses exactly one factor of two in binom(a−b,2). In particular, cleanup at *all* centers removes the cubic obstruction without a third jet iff g=1 or 2.

## Three centers where every pair fails by a different prime

Take A={0,4,9}. The one-center orders are 6,10,15 respectively. The pairs {0,4}, {0,9}, {4,9} leave quotient orders **2,3,5** respectively. All three together give order one. Thus a primitive spacing gcd is not enough to choose just two of the named second-jet centers. The grade-three unit is produced with no first-jet activity by E2(9)−2E2(4)+E2(0), but every two-center choice misses one prime.

This persists at arbitrary separation: for A={0,4D,9D} with D≡1 mod 180 the pair orders are 2D,3D,5D, while all three leave order D. For instance the first pair gives D·gcd(4,2(4D−1),9(9D−1)/2)=2D; the other two give D·gcd(9,2(4D−1)) and D·gcd(5,2(4D+1)). Relative to the shared spacing obstruction, each missing center still leaves one distinct prime. The original first-jet-only index at D=1 is 90; a single index does not encode this routing information.

## Exact replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a), C=a=>a*(a-1)/2;
function viaGcd(A,J,b=J[0]){
 return [...A.map(a=>C(a-b)),...J.map(j=>j-b)].reduce(gcd,0);
}
function viaMinors(A,J){
 const M=[...A.map(a=>[1,a,C(a)]),...J.map(a=>[0,1,a])];
 let g=0;for(let i=0;i<M.length;i++)for(let j=i+1;j<M.length;j++)for(let k=j+1;k<M.length;k++){
  const [a,b,c]=[M[i],M[j],M[k]];
  g=gcd(g,a[0]*(b[1]*c[2]-b[2]*c[1])-b[0]*(a[1]*c[2]-a[2]*c[1])+c[0]*(a[1]*b[2]-a[2]*b[1]));
 }
 return g;
}
for(let u=1;u<50;u++)for(let v=u+1;v<60;v++){
 const A=[0,u,v];
 for(let mask=1;mask<8;mask++){
  const J=A.filter((_,i)=>mask>>i&1);
  if(J.some(b=>viaGcd(A,J,b)!==viaMinors(A,J)))throw [A,J];
 }
 const g=gcd(u,v);if(viaGcd(A,A)!==g/gcd(g,2))throw "all";
}
for(let j=0;j<50;j++){
 const D=180*j+1,A=[0,4*D,9*D],J=[[A[0],A[1]],[A[0],A[2]],[A[1],A[2]],A];
 if(J.map(I=>viaGcd(A,I)/D).join()!=="2,3,5,1")throw [D,A];
}
```

This prices integral reachability at fixed centers. Real slab repairs still need bounded coefficients, available signed stencils and distinct physical slots; the square-root saturation proof addresses that separate task by reserving and refitting.
