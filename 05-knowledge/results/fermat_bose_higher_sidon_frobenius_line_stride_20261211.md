# Frobenius-stable Bose lines for higher-order Sidon extension

S284, Dec 11, 2026. In parallel to the [quadratic trace-line families](fermat_erdos44_all_prime_trace_line_sidon_families_20261211.md) and [cubic projective Singer strides](fermat_erdos44_singer_frobenius_fixed_lines_20261211.md), consider the **affine line** mechanism in extension degree \(m\), not a projective hyperplane. This keeps the ordinary \(B_m\) property from [Bose–Chowla](https://www.sciencedirect.com/science/article/pii/S0022314X21002985). Recall that a \(B_m\) set has distinct sums of unordered \(m\)-tuples, repetitions allowed.

Fix a characteristic \(p\), base \(q=p^r\), stride \(P=p^e\), and degree \(m\ge2\). A full-degree line through 1 means \(L=1+w\mathbf F_q\) with \([\mathbf F_q(w):\mathbf F_q]=m\) inside \(\mathbf F_{q^m}\). The exact number of such lines invariant under \(z\mapsto z^P\) is
\[
 \boxed{\ \sum_{d\mid m}\mu(m/d)\gcd\!\left(P-1,\frac{q^d-1}{q-1}\right)\ }.
\]
When \(q\) is a power of \(P\), this is simply \(\varphi(m)\) if \(m\mid P-1\), and zero otherwise. It is the precise divisibility condition for this family of full-degree affine lines, not a condition for all \(B_m\) constructions.

On any sequence of \(q\) tending to infinity where the number is positive, the finite subsets of \(\{0,1,P,P^2,\ldots\}\), with any fixed dilation, translation or reflection, sit in integer \(B_m\) sets of \(q-O(1)\) points in an interval of length \(q^m-1\). In particular **every** \(p,m\) admits such a family: take \(P=p^m\) and let \(r\) tend to infinity through \(\gcd(r,m)=1\). A direction of full degree in \(\mathbf F_{p^m}\) remains full degree over \(\mathbf F_{p^r}\) and is fixed pointwise by \(P\)-Frobenius. This example can work even when \(p\mid m\), by not making the base \(q\) a power of the stride \(P\).

## Fixed directions in the subfield lattice

Invariance of the line is equivalent to \([w]^P=[w]\) in the cyclic direction group \(\mathbf F_{q^m}^\times/\mathbf F_q^\times\). For each \(d\mid m\), the directions whose representatives lie in \(\mathbf F_{q^d}\) form the subgroup of order \((q^d-1)/(q-1)\). A direction's field degree cannot change on multiplying the representative by a base scalar. Hence the count of invariant directions of degree dividing \(d\) is the displayed gcd, and divisor inversion gives the formula.

If \(q=P^j\), then \((q^d-1)/(q-1)\equiv d\bmod(P-1)\); expand \(\gcd(P-1,d)=\sum_{k\mid P-1,\,k\mid d}\varphi(k)\) and invert again to get the simplification. Equivalently, in this case a line direction satisfies \(w^q=\zeta w\) with \(\zeta\in\mathbf F_P^\times\), and its degree is exactly the order of \(\zeta\). Each allowed primitive \(m\)-th root gives one direction: a ratio of two eigenvectors lies in \(\mathbf F_q\). More generally, a direction fixed by \(P\)-Frobenius has projective order dividing \(P-1\), and its field degree is at most that order (a representative of projective order \(a\) solves \(z^a\in\mathbf F_q\)). Thus any positive full-degree case here necessarily has \(P>m\), consistent with the prescribed power family being \(B_m\).

## Putting a primitive power on the line

Let \(N=q^m-1\), \(g\) be the fixed dilation, and \(M=N/\gcd(g,N)\). By [Katz's line character-sum estimate](https://web.math.princeton.edu/~nmk/old/estcharsums.pdf), every nontrivial multiplicative character has absolute sum at most \((m-1)\sqrt q\) on \(L\): scale by \(w^{-1}\) and use the full-degree generator \(w^{-1}\). Expanding subgroup indicators and applying Möbius inversion thus gives
\[
 \#\{u\in L:\operatorname{ord}(u)=M\}
 =q\,\varphi(M)/N+O_m(\sqrt q\,2^{\omega(M)}).
\]
The main term wins for fixed \(g\) and sufficiently large \(q\). The element \(u\) has a primitive \(g\)-th root \(\alpha\), by the elementary lifting of a generator of the image of a power map in a cyclic group. Since \(L\) is \(P\)-stable and contains 1, it contains \(1,u,u^P,u^{P^2},\ldots\). These give the prescribed residues in logarithms to base \(\alpha\).

For the \(B_m\) property, equality of products of \(m\) elements of \(L\) gives a polynomial in \(w\) of degree at most \(m\) and constant term zero. Divide by \(w\), which is nonzero. Degree below \(m\) forces this polynomial to be identically zero, so the original two products are identical polynomials in a free variable. Unique factorization determines the unordered tuple of base-field parameters (zero parameters are recovered from the tuple length). Taking integer representatives preserves the Sidon property; erase only unused marks below the prescribed cutoff. For \(m>2\) this gives a higher-order extension, not a solution of the ordinary [Erdős #44](https://conjectures.io/problems/erdos44-erdos-44).

Conversely, even asking for the marks \(0,g,gP\) in a single full-degree line chart already forces its \(P\)-stability, after normalizing the zero mark to 1. The two distinct points \(1,u^P\) on it span its Frobenius image. So the zero cases of the formula are actual three-mark obstructions to this fixed-stride chart mechanism.

## Exact finite replay

The polynomial-field constructor is adapted from the [five-mark chart replay](https://github.com/eliottcassidy2000/math/commit/3291db7d6b35ba697f8c12b18c50f453c586304a). The audit checks 88 degree/stride cases, all invariant directions in each, and every unordered \(m\)-tuple product on the qualifying test lines.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function field(p,m){
 const N=p**m,R=N-1,m0=(x)=>(x%p+p)%p;
 const digs=(x,k=m)=>Array.from({length:k},(_,i)=>Math.floor(x/p**i)%p);
 const pack=v=>v.reduce((s,t,i)=>s+m0(t)*p**i,0);
 const add=(x,y)=>pack(digs(x).map((t,i)=>t+digs(y)[i]));
 const sub=(x,y)=>pack(digs(x).map((t,i)=>t-digs(y)[i]));
 for(let f=1;f<N;f++)if(f%p){
  const F=digs(f);
  function times(x,y){const X=digs(x),Y=digs(y),C=Array(2*m-1).fill(0);
   for(let i=0;i<m;i++)for(let j=0;j<m;j++)C[i+j]+=X[i]*Y[j];
   for(let i=2*m-2;i>=m;i--)for(let j=0;j<m;j++)C[i-m+j]-=m0(C[i])*F[j];
   return pack(C.slice(0,m));
  }
  const g=p,powers=[1],seen=new Set([1]);let z=1;
  for(let i=1;i<R;i++){z=times(z,g);if(z===0||seen.has(z))break;seen.add(z);powers.push(z);}
  if(powers.length!==R||times(z,g)!==1)continue;
  const log=new Int32Array(N).fill(-1);powers.forEach((u,i)=>log[u]=i);
  const pow=(x,e)=>x===0?0:powers[(log[x]*e)%R];
  return {N,R,powers,pow,add,sub,times};
 }throw Error("field");
}
for(const [p,r,m] of [[2,1,2],[2,1,3],[2,1,4],[2,2,2],[2,2,3],[2,3,3],[3,1,3],[3,1,4],[5,1,3],[5,1,4],[7,1,3]]) {
 const q=p**r,{powers,N,pow,add,times}=field(p,r*m),M=(N-1)/(q-1);
 const scalars=Array.from({length:N},(_,x)=>x).filter(x=>pow(x,q)===x);
 for(let e=1;e<=8;e++){
  const P=p**e;let actual=0;const divisors=[];
  for(let j=1;j<=m;j++)if(m%j===0)divisors.push(j);
  const primitiveCounts={};
  for(const d of divisors)primitiveCounts[d]=gcd(P-1,(q**d-1)/(q-1))-
      divisors.filter(j=>j<d&&d%j===0).reduce((s,j)=>s+primitiveCounts[j],0);
  for(let i=0;i<M;i++)if(i*(P-1)%M===0){
   const w=powers[i];
   if(divisors.some(d=>d<m&&pow(w,q**d)===w))continue;
   actual++;
   const L=scalars.map(a=>add(1,times(a,w)));
   if(L.includes(0)||L.some(u=>!L.includes(pow(u,P))))throw Error("line");
   const products=new Set();
   function walk(cnt,j,u) {
     if(!cnt){if(products.has(u))throw Error("not B_m");products.add(u);return;}
     for(let k=j;k<L.length;k++)walk(cnt-1,k,times(u,L[k]));
   }
   walk(m,0,1);
  }
  if(actual!==primitiveCounts[m])throw Error([p,r,m,e,actual,primitiveCounts[m]]);
 }
}
console.log("88 stride and degree cases passed");
~~~
