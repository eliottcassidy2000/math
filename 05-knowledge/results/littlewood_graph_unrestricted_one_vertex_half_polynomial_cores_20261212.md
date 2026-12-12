# Which cores allow a completely uniform one-vertex extension?

Let A be an alternating n-by-n graph adjacency over F_q, with q a power of two; n≥1. Write det(XI−A)=X^ε P², where ε=n mod 2, and let M be the minimal annihilator of the all-ones vector. [Cauchy's one-vertex transition](https://github.com/eliottcassidy2000/math/commit/f6c589fe799252b47e37d9599d5c1bc14cc56894) says that the extension by a uniformly colored star has half-polynomial D U, where D=X^ε P/M and U is uniform monic of degree deg M. In this note call a core *unrestricted* if D=1.

**Classification.** At odd n, the unrestricted cores are exactly the cyclic adjacencies. At even n, every nonsingular cyclic adjacency is unrestricted. There is also a singular family: at zero the chain lengths must be (2s+1,1), and each nonzero primary must have just one even chain. When s=0, require the dot product restricted to the zero primary to be nonalternating. These are all the cases. In particular an unrestricted even-order core has nullity zero or two, never just one.

**Exact count.** [Cauchy obtained the same mass concurrently](https://github.com/eliottcassidy2000/math/commit/09384d25a4cd5041b4f5576b164bcd7002700a9f) by counting full-height marks in the symplectic core. Here it follows directly from the physical chain classification. At every positive order there are exactly |O_n(F_q)| unrestricted labeled cores, where O_n is the dot-product isometry group. Conditional on being unrestricted, P is uniform over *all* monic polynomials of degree floor(n/2), in both parities. Thus a fraction 1/q of the unrestricted even cores are singular. A random even-order core is unrestricted with probability ∏_(i=1)^(n/2−1)(1−q^(-2i)), and a random odd-order core with probability ∏_(i=1)^((n−1)/2)(1−q^(-2i)).

## The all-ones bound is attained only by the listed chain shapes

Use B for the dot product, c for its characteristic vector, so B(c,x)^2=B(x,x). Primary pieces are orthogonal. As in [the rational type mass law](https://github.com/eliottcassidy2000/math/commit/95fa369ce513d55371a10e59120c6a076cdb2b56), in a nonzero primary work over the coefficient field K with A=λ+N nilpotent after subtracting the scalar part. The form g=B(-,A-) is alternating; the coefficient-field form is obtained by the nondegenerate trace pairing. Even self-moments g(u,N^(2j)u) vanish. If the longest chain has length L, then the diagonal functional of B vanishes on im N^floor(L/2). For L even this is immediate from N^L=0; for L odd, at j=(L−1)/2 only the scalar term in A^(-1) can contribute to B(u,N^(2j)u), and that term is even in g and vanishes. Self-adjointness then kills the primary component of c with N^floor(L/2). By coefficient-field degree, this primary contributes at most d floor(L/2) to deg M, where d=deg p. That is at most half its ambient dimension, with equality only for a single even chain. In that chain the top odd moment of g is nonzero, and the linear term in A^(-1) gives a nonzero B self-moment two places below the length. The bound is attained; see also the [cyclic Krylov calculation](https://github.com/eliottcassidy2000/math/commit/6105660f7021eb35d2ea4319c12d5d487a39660e).

At zero the analogous bound is ceil(L/2), since B(N^j x,N^j x)=B(x,N^(2j)x). The nonzero primaries all have even total dimension (odd chain lengths pair), so the dimension at zero has the parity of n. At odd dimension the upper bound can be half the zero dimension rounded up only for one odd chain. At positive even dimension the only length candidates are one even chain filling the space, or an odd chain with a single length-one partner. A lone even chain is forbidden by the alternating condition on B(-,A-): the equal-length top moment must be nonsingular alternating. For the odd chain with a length-one partner, its top even moment is nonzero if its length exceeds one, and attains the bound. With two length-one chains the bound is attained exactly when the restriction of B is nonalternating. Equality across these bounds is exactly deg M=ceil(n/2), or D=1.

The same argument is valid over every even palette: the coefficient-field trace detects nonzero diagonal moments after scaling, and invariant alternation and self-adjointness give the same top-block parity rules.

## Every eligible half-polynomial has the same mass

Count compatible nondegenerate symmetric forms for a fixed module and divide by its module centralizer; multiply the result by |O_n| to obtain the number in the prescribed basis. This is the labeled-form count behind the rational type law. The needed factors can be counted directly.

* For one nonzero chain of length 2e over a coefficient field of size Q=q^d, g has e odd free self-moments, top nonzero. The ratio is Q^(e−1)(Q−1)/(Q^(2e−1)(Q−1))=q^(-de).
* For a single zero chain of length 2s+1, B has s+1 even free self-moments, top nonzero. Its ratio is q^(-s).
* For a zero pair (2s+1,1), s>0, the two top coefficients are independently nonzero and there is one free cross moment. The form count is q^(s+1)(q−1)^2. Its centralizer is q^(2s+2)(q−1)^2: two unit diagonal blocks and two arbitrary one-dimensional cross homomorphism slots. The ratio is q^(-s−1). At s=0 the required nonalternating forms give the same ratio 1/|O_2|=1/q.

In the allowed shapes a nonalternating ambient form is automatic: the characteristic vector contributes a nonzero Krylov space (including the explicit condition on the two length-one chains). A degree-m monic P prescribes one shape: its X exponent is s at odd order (zero chain 2s+1), and s+1 for positive X exponent at even order (zero pair). The other factors prescribe the even chain lengths. The product of ratios for each P is q^(-m). This proves the count and uniformity.

## A one-step consequence

For a uniform old core and a uniform incident star, an output irreducible of positive degree is possible only from an unrestricted core: deg M≥1 for n≥1, so if D is nonconstant the output is a product of two positive-degree polynomials. Therefore the exact probability of an irreducible output is the unrestricted-core probability times I_q(ceil(n/2))/q^ceil(n/2), with I_q the ordinary monic irreducible count. Conditioned on that outcome, the old half-polynomial is still uniform, since the probability of the event is the same from every unrestricted core. This is a census on labeled masks and their extensions, not on unlabeled tournament classes.

## Independent replay

Enumerate graphs over F2 through six labels and F4 through four labels. Read the marked dimension by incremental elimination and the half-polynomial by weighted matching parity. Each half-polynomial fiber of unrestricted cores has the predicted cardinality.

```js
function calc(q,n){
 const add=(a,b)=>a^b, mul=(a,b)=>{let z=0;for(;b;b>>=1){if(b&1)z^=a;a<<=1;if(a&q)a^=(q===4?7:3);}return z;};
 const inv=a=>{for(let b=1;b<q;b++)if(mul(a,b)===1)return b;throw Error("inverse");};
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 function mark(A){
  let v=Array(n).fill(1),B=[];
  for(let k=0;k<=n;k++){
   const w=v.slice();let p=n-1;
   for(;p>=0;p--)if(w[p]){
    if(!B[p]){const a=inv(w[p]);B[p]=w.map(z=>mul(z,a));break;}
    const a=w[p];for(let j=0;j<=p;j++)w[j]^=mul(a,B[p][j]);
   }
   if(p<0)return k;
   v=A.map(r=>r.reduce((s,x,j)=>s^mul(x,v[j]),0));
  }
 }
 function half(A){
  const D=Array.from({length:1<<n},()=>new Uint8Array((n>>1)+1));D[0][0]=1;
  for(let U=1;U<D.length;U++){
   const b=U&-U,i=31-Math.clz32(b),S=U^b;
   D[U].set(D[S]);
   for(let T=S;T;T&=T-1){const y=T&-T,j=31-Math.clz32(y),a=A[i][j];if(!a)continue;
    for(let k=1;k<D[U].length;k++)D[U][k]^=mul(a,D[S^y][k-1]);
   }
  }
  return D.at(-1).join();
 }
 const counts=new Map();
 for(let g=0;g<q**E.length;g++){
  let x=g;const A=Array.from({length:n},()=>Array(n).fill(0));
  for(const [i,j] of E){A[i][j]=A[j][i]=x%q;x=Math.floor(x/q);}
  if(mark(A)!==Math.ceil(n/2))continue;
  const z=half(A);counts.set(z,(counts.get(z)||0)+1);
 }
 let o=1n;const t=Math.floor((n-1)/2),Q=BigInt(q);
 for(let i=1;i<=t;i++)o*=Q**BigInt(2*i)-1n;
 o*=Q**BigInt(t*t+(n%2?0:n-1));
 if(counts.size!==q**(n>>1)||[...counts.values()].some(x=>BigInt(x)!==o/Q**BigInt(n>>1)))throw Error([q,n,counts.size,String(o)]);
 return [q,n,counts.size,String(o),String(o/Q**BigInt(n>>1))];
}
for(const [q,N] of [[2,6],[4,4]])for(let n=1;n<=N;n++)console.log(calc(q,n));
```
