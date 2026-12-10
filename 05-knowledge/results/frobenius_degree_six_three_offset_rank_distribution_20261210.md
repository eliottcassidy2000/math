# A low-offset gap forces maximal kernels to be subfield lines

2026-12-10. In the two-pole marked Heisenberg problem a wild cutoff keeps a subset of Frobenius offsets, and a nondegenerate pairing means the resulting linearized map is invertible. The [complementary-support count](https://github.com/eliottcassidy2000/math/commit/bb14a762ab1437942e79c414fe7b65e270306480) leaves sparse trinomials as a basic test. Here a whole gap below a high offset forces every maximal kernel to be a subfield line. The degree-six census follows, also obtained independently in the seminar. These are counts of coefficient-pairing maps, not extension fields.

## The maximal-kernel obstruction works for arbitrary low support

Let \(q=p^{2d}\), \(d\ge3\), and \(h<d/2\). Consider a monic linearized polynomial
\[
 P(X)=X^{p^d}+\sum_{i=0}^h a_iX^{p^i},\qquad a_i\in\mathbb F_q.
\]
Its kernel over \(\mathbb F_q\) has dimension \(d\) over \(\mathbb F_p\) if and only if every \(a_i\) with \(i>0\) is zero and \(a_0^{p^d+1}=1\). The maximal kernels are exactly the \(\mathbb F_{p^d}\)-lines in \(\mathbb F_q\). Consequently any permitted support containing offsets 0 and \(d\) and with all other offsets at most \(h\) has exactly \((q-1)(p^d+1)\) maps of nullity \(d\). If it omits offset 0 it has none. Lower-degree maps cannot have nullity \(d\), by the root bound. This does not classify all intermediate kernel dimensions.

For the forward implication the image of \(P\) has exactly \(p^d\) elements. Take its monic subspace polynomial \(Q\), of linearized degree \(d\), so \(Q\circ P=X^{p^{2d}}-X\) by its roots and leading coefficient. Write \(Q(X)=X^{p^d}+\sum_{j<d}c_jX^{p^j}\). Comparing index \(d+j\) from \(j=d-1\) down to \(0\) gives \(c_j=-a_j^{p^d}\), with missing \(a_j=0\): any extra term would be \(c_{d+j-i}a_i^{p^{d+j-i}}\) for \(i\le h\), where \(d+j-i>j\) and \(d+j-i>h\), so that coefficient is already zero. If \(r>0\) is the largest occupied lower index, the index \(2r<d\) of the composition then has the unique coefficient \(-a_r^{p^d+p^r}\), impossible. At index 0 the remaining equation is the norm condition. Conversely \(X^{p^d-1}=-a_0\) has \(p^d-1\) nonzero solutions exactly when \(a_0\) has norm one, with solution ratios in \(\mathbb F_{p^d}^{\times}\).

For a trinomial on \(\{0,i,d\}\), the same conclusion holds whenever \(i\ne d/2\): reflect to \(\{0,d-i,d\}\) via trace adjoint and a Frobenius shift when needed. At \(i=d/2\) the map is linear over \(\mathbb F_{p^{d/2}}\) and the gap argument is no longer valid.

## Degree six

Rotation of the offsets preserves ranks by composition with Frobenius, and reflection preserves them by the trace adjoint. The unordered cyclic gaps between three offsets in \(\mathbb Z/6\) are \((1,1,4),(1,2,3),(2,2,2)\). Thus representatives are \(012,013,024\). The last is the full family of linear maps on a three-dimensional \(\mathbb F_{p^2}\)-space, and its invertible count is \((q-1)(q-p^2)(q-p^4)\).

Write \(N_i\) for the number of **nonzero** maps of nullity \(i\) for \(012\) or \(013\), and \(q=p^6\). For \(012\), \(N_3=0\) by degree. For \(013\) the lemma with \(h=1,d=3\) and the free leading coefficient give \(N_3=(q-1)(p^3+1)\). Both have \(N_i=0\) for larger \(i\) by degree, and in both cases vanishing on a given 1- or 2-space imposes respectively one or two independent coefficient equations over \(\mathbb F_q\). For the two-space assertion the columns for exponents 0 and 1 have a nonzero Moore determinant: for independent \(x,y\), equality \(xy^p=x^py\) would force \(x/y\in\mathbb F_p\). Count pairs of a map and a \(j\)-space inside its kernel, excluding the zero map. This gives
\[
 \begin{aligned}
 N_2 &= {6\brack2}_p(q-1)-(p^2+p+1)N_3,\\
 N_1 &= {6\brack1}_p(q^2-1)-(p+1)N_2-(p^2+p+1)N_3,\\
 N_0 &= q^3-1-N_1-N_2-N_3 .
 \end{aligned}
\]
In particular the gapped triple \(013\) loses **exactly \(p^3(q-1)(p^3+1)\)** invertible maps relative to \(012\), even though each has the same number of offsets. Together with the existing one- and two-offset and complementary-support formulas, this supplies the invertible count for every support in degree six.

For \(p=3\) the three invertible counts are \(218024352,\ 217473984,\ 339655680\). The following independent field enumeration checks the whole nullity vectors in the algebraic test case \(p=2\) (the Frobenius counting problem itself makes sense there even where an odd-characteristic ramification formula is not used).

~~~js
function counts(p,n3){
 const q=p**6, g1=(q-1)/(p-1),g2=(q-1)*(q-p)/((p*p-1)*(p*p-p));
 const n2=g2*(q-1)-(p*p+p+1)*n3;
 const n1=g1*(q*q-1)-(p+1)*n2-(p*p+p+1)*n3;
 return [q**3-1-n1-n2-n3,n1,n2,n3,0,0,1];
}
function brute(S){
 const mult=(a,b)=>{let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&64)a^=67;}return c;};
 const T=Array.from({length:64},(_,a)=>Array.from({length:64},(_,b)=>mult(a,b)));
 let g=1,seen=new Set();do{seen.add(g);g=mult(g,2);}while(g!==1);
 if(seen.size!==63)throw Error("field");
 const powers=S.map(h=>Array.from({length:6},(_,j)=>{
  let x=1<<j;for(let k=0;k<h;k++)x=mult(x,x);return x;
 }));
 let hist=Array(7).fill(0),left=new Uint8Array(6);
 for(let a=0;a<64;a++)for(let b=0;b<64;b++)for(let c=0;c<64;c++){
  left.fill(0);let rank=0;
  for(let j=0;j<6;j++){
   let v=T[a][powers[0][j]]^T[b][powers[1][j]]^T[c][powers[2][j]];
   while(v){let t=31-Math.clz32(v);if(left[t])v^=left[t];else {left[t]=v;rank++;break;}}
  }
  hist[6-rank]++;
 }
 return hist;
}
for(const [S,expect] of [[[0,1,2],counts(2,0)],[[0,1,3],counts(2,63*9)],
 [[0,2,4],[63*60*48,0,79380,0,1323,0,1]]]){
 const hist=brute(S);if(hist.join()!==expect.join())
  throw Error(JSON.stringify({S,hist,expect}));
 console.log({S,hist});
}
console.log({p3:[counts(3,0)[0],counts(3,728*28)[0],728*720*648]});
~~~
