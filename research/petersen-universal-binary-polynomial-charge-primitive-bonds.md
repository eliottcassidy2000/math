# One integral Petersen charge works over every characteristic

The [Petersen characteristic-by-characteristic charge classification](petersen-small-characteristic-charge-exact-five-and-three.md) originally chose separate vectors at each prime. Here one marked integral column works over **every** residue rational function field F_p(t), and at every positive real t. Its degree four is minimal for this universal-polynomial task. No scalar coordinate or root is chosen separately at the primes.

## The column

Use the outer pentagon 0,…,4, inner pentagram 5,…,9, and spokes i↔i+5. The rows below are the coefficients of 1,t,t²,t³,t⁴, in vertex order:

```
1  0  1  0  0
1  1  0  0  0
1  0  0  0  1
1  1  0  0  0
1  0  1  1  0
1  0  0  0  1
1  1  1  1  0
1  1  0  1  1
1  0  1  1  0
-9  -4  -4  -4  -3
```

The last row is the negative sum of the others. For each of the 191 Petersen bond shores not containing vertex 9, the coefficient gcd of its charge sum is 1. Thus no rational prime erases any whole bond polynomial. Only 2,3,5,7 need checking: the positive constant coefficient of every such sum is the number of vertices in that shore, at most 9. A degree-three column would yield just four F₂ coefficients per vertex and hence a four-coordinate Petersen charge, already excluded. This proves minimum degree four.

## What this means as an integral comparison

Let A=Z[t] and S be any spanning support of old (oriented incidence) arcs. Quotienting by its old columns gives one coordinate in A per connected component (or the total-zero submodule, if the ambient incidence space already imposes total zero). The new vector consists of the component charge sums. If S is connected it is zero. Otherwise at least one component is a bond shore: contract the components and take a leaf of a spanning tree. Its charge polynomial stays nonzero modulo every p by the primitive-coefficient certificate.

Consequently the rank increments correctly on the **same** polynomial column over Q(t) and every F_p(t). The integral quotient by the old and new columns is even flat over Z: if p·v=f·w in the old free component quotient, reduction mod p and a nonzero component of w over the domain F_p[t] imply that p divides f, so the image of v is zero. The case w=0 is free. This also permits any finite-field specialization whose parameter has degree at least five over F_p. Frobenius substitution t↦t^p keeps all these nonzero polynomial tests; it is not a descent isomorphism. At a positive real t the chosen shore not containing 9 has positive charge, without adjusting the integral vector. This is an all-prime, degree-four polynomial rank diagnostic with no prime discarded, not a construction over Spec(Z) or a proof of an archimedean height inequality. A fixed algebraic specialization valid at every prime of a number field is a stronger claim not made here.

## Short verifier

```javascript
const w=[[1,0,1,0,0],[1,1,0,0,0],[1,0,0,0,1],[1,1,0,0,0],[1,0,1,1,0],[1,0,0,0,1],[1,1,1,1,0],[1,1,0,1,1],[1,0,1,1,0],[-9,-4,-4,-4,-3]];
const E=Array(10).fill(0);
function edge(a,b){E[a]|=1<<b;E[b]|=1<<a;}
for(let i=0;i<5;i++){edge(i,(i+1)%5);edge(i+5,5+(i+2)%5);edge(i,i+5);}
function conn(m){
 let seen=m&-m,left=seen;
 while(left){let a=left&-left;left^=a;let b=E[31-Math.clz32(a)]&m&~seen;seen|=b;left|=b;}
 return seen===m;
}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
let n=0;
for(let x=1;x<512;x++)if(conn(x)&&conn(1023^x)){
 let c=w[0].map((_,j)=>w.reduce((r,z,i)=>r+((x>>i)&1)*z[j],0));
 if(c.reduce(gcd,0)!==1)throw Error("nonprimitive bond "+x);
 n++;
}
if(n!==191||w[0].some((_,j)=>w.reduce((r,z)=>r+z[j],0)))throw Error("certificate");
```
