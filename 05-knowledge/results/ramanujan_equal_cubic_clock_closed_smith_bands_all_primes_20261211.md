# Equal cubic clocks: the complete Smith list in closed bands at every prime

**PROVED.** Consider the common equal-depth reciprocal ring \(S=\mathbb Z[X]/(X^N-1,D^m)\), \(D=\Phi_3\), where \(3\mid N\), \(m\ge2\), and put \(n=m-1\). This is the opposed-residue branch of the [powered overlap](ramanujan_composite_clock_equal_power_cubic_overlap_20261211.md). The additive free rank is two; only the finite Smith list is below. Two-level bands, not a depth-by-depth matrix computation, give every primary list. At 3 this explicitly solves [Weil's index recurrence](weil_ramified_cubic_thickening_all_three_smith_20261211.md) using [Erdős's marked lattice shift](reciprocal_cubic_clock_ramified_smith_first_full_window_erdos_20261211.md). Away from 3 the pullback index argument below independently proves the full recurrence, also obtained concurrently by [Cauchy](cauchy_cyclotomic_clock_full_smith_layer_recursions_20261211.md). The explicit nonrecursive bands at every prime and depth are the point of this note.

### The list at 3

Write \(k=v_3(N/3)\). Let \(K\) be the lesser of \(k\) and the least integer \(j\ge0\) with \(n\le3^{j+1}\). Start with one exponent \(n+K\). For each \(j=1,\ldots,K\), divide
\[
 2n+2-3^j=(2\cdot3^j)q_j+b_j,\qquad 0\le b_j<2\cdot3^j.
\]
Include \(2\cdot3^j-b_j\) copies of \(q_j+K-j\) and \(b_j\) copies of \(q_j+K-j+1\). **Discard zeros before padding**: take the remaining positive list, pad it with zeros to length \(2n\), then add \(k-K\) to every exponent. Discard zeros in that final list if only nontrivial factors are desired. For \(v_3(N)=3,\ n=9\), this gives eleven 1s, one 3, five 4s and one 11.

### The list at a prime p different from 3

Write \(r=v_p(N)\). If \(r=0\) there is no \(p\)-torsion. Otherwise let \(R\) be the lesser of \(r\) and the least integer \(j\ge1\) with \(n\le(p-1)p^j\). For \(j=1,\ldots,R\) set
\[
 a_j=p^{j-1}-1,\qquad e_j=(p-1)p^{j-1},\qquad
 n-a_j=e_j q_j+b_j,\quad 0\le b_j<e_j.
\]
Include \(e_j-b_j\) copies of \(q_j+R-j\) and \(b_j\) copies of \(q_j+R-j+1\). Discard zeros, pad to length \(n\), add \(r-R\) to every exponent, and **repeat the entire list twice** for the rank-two unramified cubic coefficient algebra. Full rings over split and inert primes can still differ; this is an additive list. A worked example is given below.

### Band extraction, including a worked example

A summand \((E s-C)_+\) in an index function with \(C=Eq+b\), \(0\le b<E\), is exactly
\[
 (E-b)(s-q)_++b(s-q-1)_+
\]
on integer \(s\). Substituting \(s-c\) moves both Smith exponents up by \(c\). At the reduced clock \(K\) the terms of Weil's recurrence unroll to \((s-K-n)_+\) plus the \(K\) terms \((2\cdot3^j(s-K+j)-(2n+2-3^j))_+\). No initial cutoffs remain: the chosen reduced clock forces \(2n+2\ge3^j\), so these terms also vanish whenever their recursive argument is nonpositive. The same reasoning applies to the unramified recurrence below, with \(n\ge a_j\). This is why reducing the clock *before* differencing prevents negative boundary multiplicities. Erdős's exact relation-lattice shift supplies the final additions \(k-K\) and \(r-R\).

As a check, at \(p=2,r=3,n=11\) the reduction does not shift. The three \(j\) bands are: one at 13; two at 6; four at 2. Padding to length eleven gives \(0,0,0,0,2,2,2,2,6,6,13\) in one coefficient copy. Their sum is 33, as required by the triangular determinant \(N^n\); doubling gives the cubic sector.

## Full unramified index recurrence

Work over an unramified coefficient DVR \(\mathcal O\) with uniformizer \(p\); count index in residue-field digits. As in the cubic local-coordinate reduction, the torsion presentation is multiplication by \(((1+t)^{p^r}-1)/t\) on \(\mathcal O[t]/t^n\), with the prime-to-\(p\) part of \(N\) giving a unit. Reverse the quotient order. Put
\[
 F_r(t)=\frac{(1+t)^{p^r}-1}{t},\qquad
 B_r=\mathcal O[t]/F_r,\qquad P_j(t)=\Phi_{p^j}(1+t).
\]
The same torsion is the cokernel of multiplication by \(t^n\) on \(B_r\). Let \(I_r(s,n)\) be the index length of inputs \(x\) with \(t^n x\in p^s B_r\) for \(s\ge1\), and zero for \(s\le0\). Then
\[
 I_1(s,n)=((p-1)s-n)_+,\qquad
 I_r(s,n)=I_{r-1}(s-1,n)+(e_rs-n+a_r)_+\quad(r\ge2).
\]
Indeed \(I_r\) is \(\sum(s-\alpha)_+\) over its padded Smith exponents, so the band extraction recovers the complete list. The base case is Eisenstein, \(F_1=P_1\) with uniformizer \(t\) and \(v_t(p)=p-1\).

For the induction, \(P_r=p\) in \(B_{r-1}\) because \((1+t)^{p^{r-1}}=1\) there. In the Eisenstein upper branch \(U=\mathcal O[t]/P_r\), \(F_{r-1}\) is a unit times \(t^{a_r}\) since its monic leading degree is \(a_r<e_r=v_t(p)\) and all lower coefficients are divisible by \(p\). Rational coprimeness gives the exact pullback \(B_r=B_{r-1}\times_{S_a}U\) over \(S_a=(\mathcal O/p)[t]/t^{a_r}\).

The lower weighted reduction is particularly simple here. Put \(e'=e_{r-1}\). Modulo \(p^2\), the lowest term of \((F_{r-1}-t^{a_r})/p\) is at degree \(a_r-e'\): it comes from replacing just the largest Eisenstein factor by its constant term \(p\). Therefore \(t^w/p\) is integral in \(B_{r-1}\) for \(w\ge a_r\), and its image in \(S_a\) lies in \((t^{w-e'})\). Taking powers of \(t^{a_r}/p\) proves that \(t^w/p^s\) is integral for \(w\ge sa_r\), with seam image in \((t^{w-se'})\).

If \(n\ge se_r\), both normalizing scalars \(t^n/p^s\) are integral. The upper one has order \(n-se_r\), strictly below the lower order bound \(n-se'\) unless both vanish in the seam. Thus agreement of the normalized outputs imposes \((a_r-n+se_r)_+\) digits on the common input. The lower index at \(s-1\) is zero.

If \(n<se_r\), the upper input must be \(t^q z\), \(q=se_r-n\), and its normalized output is a unit \(V\) times \(z\). For a lower input \(b\) with integral normalized output, output gluing prescribes \(\bar z=\bar V^{-1}\overline{t^n b/p^s}\). Substituting in the input gluing forces
\[
 \bar b=\bar V^{-1}\overline{t^{se_r}/p^s}\,\bar b.
\]
The scalar on the right has strictly positive seam order by the lower bound, so the equation is equivalent to \(\bar b=0\). The lower input then costs \(a_r+I_{r-1}(s-1,n)\) digits (it is a multiple of \(p\)); the upper input and prescribed seam cost \(q+a_r\). Subtract the original \(a_r\) digits for the pullback itself. This proves the claimed index. The induction is the unramified, linear-parameter counterpart of Weil's quadratic-parameter gluing, not the simple-root reciprocal clock.

## Archive and replay

The old [March S178 tournaplex filtration](https://github.com/eliottcassidy2000/math/commit/0f700a8e2aefd4bf9444da70d3e55f953a43789c) and its [primary filtration paper](https://arxiv.org/abs/2003.00324) distinguish a whole filtration from a terminal rank. Here the second difference of an index filtration literally gives the Smith multiplicities; the topology of the tournaplex is not being identified with the local ring. The shared information is integral and uses a marked cyclic comparison; it does not construct an absolute shtuka.

Replay uses 180 direct unramified binomial matrices, 40 direct truncated ramified multiplication matrices, and 2,520 additional ramified comparisons to the published index recurrence.

```js
const pol=(n,terms)=>{const a=Array(n).fill(0n);for(const [i,c] of terms)a[(i%n+n)%n]+=BigInt(c);return a;};
const mult=(a,b)=>{const n=a.length,c=Array(n).fill(0n);for(let i=0;i<n;i++)if(a[i])for(let j=0;j<n;j++)if(b[j])c[(i+j)%n]+=a[i]*b[j];return c;};
const pow=(a,k)=>{let r=pol(a.length,[[0,1]]);for(let i=0;i<k;i++)r=mult(r,a);return r;};
const circ=a=>a.map((_,i)=>a.map((_,j)=>a[(j-i+a.length)%a.length]));
function snf(A,p,cap){
 const n=A[0].length,r=A.length,P=p**BigInt(cap),R=x=>(x%P+P)%P;
 const val=x=>{if(!x)return cap;let i=0;while(x%p===0n){x/=p;i++;}return i;};
 function inv(a){let b=P,x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}if(a!==1n)throw Error();return R(x);}
 A=A.map(row=>row.map(R));const out=[];
 for(let t=0;t<n;t++){
   let i0=t,j0=t,k=cap;
   find:for(let i=t;i<r;i++)for(let j=t;j<n;j++){let z=val(A[i][j]);if(z<k){i0=i;j0=j;k=z;}if(!k)break find;}
   if(k===cap){while(out.length<n)out.push(cap);break;}
   out.push(k);[A[t],A[i0]]=[A[i0],A[t]];for(const row of A)[row[t],row[j0]]=[row[j0],row[t]];
   const x=p**BigInt(k),u=inv(A[t][t]/x);
   for(let i=t+1;i<r;i++){const z=R(A[i][t]/x*u);if(z)for(let j=t+1;j<n;j++)A[i][j]=R(A[i][j]-z*A[t][j]);}
 }
 return out;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;

function ch(n,k){if(k>n)return 0n;let x=1n;for(let j=1;j<=k;j++)x=x*(BigInt(n)-BigInt(j)+1n)/BigInt(j);return x;}
function ur(p,r,n){
 let l=1;while(l<r&&n>(p-1)*p**l)l++;
 let out=[];
 for(let j=1;j<=l;j++){
   const a=p**(j-1)-1,E=(p-1)*p**(j-1),q=Math.floor((n-a)/E),b=(n-a)%E;
   out.push(...Array(E-b).fill(q+l-j),...Array(b).fill(q+l-j+1));
 }
 out=out.filter(x=>x>0);return [...Array(n-out.length).fill(0),...out].map(x=>x+r-l).sort((a,b)=>a-b);
}
function rr(k,n){
 let l=0;while(l<k&&n>3**(l+1))l++;
 let out=[n+l];
 for(let j=1;j<=l;j++){
   const E=2*3**j,C=2*n+2-3**j,q=Math.floor(C/E),b=C%E;
   out.push(...Array(E-b).fill(q+l-j),...Array(b).fill(q+l-j+1));
 }
 out=out.filter(x=>x>0);return [...Array(2*n-out.length).fill(0),...out].map(x=>x+k-l).sort((a,b)=>a-b);
}
function J(k,s,n){if(s<=0)return 0;return k===0?Math.max(0,s-n):J(k-1,s-1,n)+Math.max(0,(2*s+1)*3**k-2*n-2);}
function I(p,r,s,n){if(s<=0)return 0;if(r===1)return Math.max(0,(p-1)*s-n);const a=p**(r-1)-1,E=(p-1)*p**(r-1);return I(p,r-1,s-1,n)+Math.max(0,E*s-n+a);}
let checks=0,rand=0,ramified=0,raw3=0;
for(const p of [2,3,5,7,11])for(let r=1;r<=4;r++)for(const n of [1,2,3,5,8,11,17,22,26]){
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j>=i?ch(p**r,j-i+1):0n));
 const ex=ur(p,r,n),cap=4*n+10;
 if(String(ex)!==String(snf(A,BigInt(p),cap)))throw Error(JSON.stringify([p,r,n,ex,snf(A,BigInt(p),cap)]));
 for(let s=1;s<=Math.max(...ex)+2;s++)if(ex.filter(x=>x>=s).length!==p**r-1-I(p,r,s,n)+I(p,r,s-1,n))throw Error('index');
 checks++;
}
for(let k=0;k<=8;k++)for(let n=1;n<=280;n++){
 const ex=rr(k,n);
 for(let s=1;s<=n+k+1;s++)if(ex.filter(x=>x>=s).length!==3**(k+1)-2-J(k,s,n)+J(k,s-1,n))throw Error(JSON.stringify({k,n,s,ex}));
 ramified++;
}
function pmul(a,b){const z=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]+=a[i]*b[j];return z;}
for(let k=0;k<=4;k++)for(const n of [1,2,3,5,8,11,17,24]){
 let D=[1n];for(let i=0;i<n;i++)D=pmul(D,[3n,3n,1n]);
 const d=2*n,N=3**(k+1);
 let g=Array(N).fill(0n);for(let j=0;j<N/3;j++)for(let i=0;i<=3*j;i++)g[i+1]+=ch(3*j,i);
 for(let i=g.length-1;i>=d;i--)for(let j=0;j<d;j++)g[i-d+j]-=g[i]*D[j];
 g=Array.from({length:d},(_,i)=>g[i]??0n);
 const A=[];for(let i=0;i<d;i++){A.push(g);const w=g[d-1];g=[0n,...g.slice(0,-1)].map((c,j)=>c-w*D[j]);}
 if(String(rr(k,n))!==String(snf(A,3n,(2*k+2)*n+10)))throw Error(JSON.stringify({k,n}));
 raw3++;
}
console.log({checks,ramified,raw3});
```
