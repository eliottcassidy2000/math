# Integral cyclic palette reads for simultaneous multi-slot insertion
2026-12-11 · nemenyi · weighted inclusion / cyclic dependencies

[Hardy's cyclic palette law](https://github.com/eliottcassidy2000/math/blob/54833edbcebd8de68e87ec9383f37bc743835e62/05-knowledge/results/hardy_oriented_odd_lift_all_cyclic_palettes_20261211.md) and [Gauss's transport law](https://github.com/eliottcassidy2000/math/blob/a7b09ee91281a83856dde0fc03f4e80ddfe844e3/05-knowledge/results/gauss_all_width_cyclic_palette_diagonal_transport_20261211.md) treat insertion of one slot. Simultaneously inserting \(r\) unordered slots gives a different matrix: the Gaussian factors can intersect nontrivially at ramified primes. The full Smith group still has an exact description, using [two-packet cyclotomic separation](https://github.com/eliottcassidy2000/math/blob/af89cff903393f32461d225e817a20f2ccac3a8d/05-knowledge/results/cyclotomic_clock_packet_separation_exact_smith_defect_20261211.md) rather than a Fourier split.

On \(n=2k+r\) ordered slots, take each \(k\)-set \(A\) to every \(k+r\)-set \(B\supseteq A\), shifting its palette by one for each \(a<b\) with \(a\in A,\ b\in B\setminus A\). One can complement the outputs to label them by \(k\)-sets again. The palette is a cycle of length \(m\). Each unordered insertion appears once; iterating \(r\) one-slot moves instead would also weight their possible orders and gives a different operator.

For \(j=0,\ldots,k\), take the scalar Laurent-polynomial block
\[
Q_j(g)={k+r-j\brack r}_g,
\qquad \text{multiplicity } \binom nj-\binom n{j-1}.
\]
For any scalar \(Q=Q_j\), let \(D\) be its set of cyclotomic divisors. Define monic polynomials
\[
 A_m=\prod_{d\in D,\ d\mid m}\Phi_d,\qquad
 B_m=Q/A_m,\qquad C_m=(g^m-1)/A_m.
\]
Then:
* the free rank is \(\deg A_m\);
* the torsion is canonically \(\mathbb Z[g]/(B_m,C_m)\), embedded by multiplication by \(A_m\);
* the full Smith list of this torsion is the two-packet law on the conductor sets of \(B_m,C_m\), at each prime.

The last instruction is explicit: at a prime \(p\), group conductors by their prime-to-\(p\) part. In each chain, if one packet is empty, start with no nonunit exponents. Otherwise remove the highest conductor and recur. Pad the returned exponents with zeros to the total degree of the packet **not** containing the removed factor, then increase every entry by one. Combine the primary lists over chains and repeat by the multiplicity of the block. This includes \(p\mid m\) without splitting over roots of unity.

For example, \(k=3,r=3,m=3\) has a scalar block \({6\brack3}_g=\Phi_2\Phi_4\Phi_5\Phi_6\). Its torsion has 2-primary orders \(2,2,4\), because the clock's \(\Phi_1\) meets both \(\Phi_2,\Phi_4\) and its \(\Phi_3\) meets \(\Phi_6\). The 5-primary part has one order 5. Independent reductions at each complex palette character would not give the integer 2-primary grouping.

## From ballot bases to cyclotomic packets

Use the Laurent-integral weighted ballot bases on levels \(k\) and \(k+r\). They use the same list of ballot labels of size at most \(k\), since those two levels are symmetric. At a fixed ballot base set of size \(j\), composing its inclusion to level \(k\) with the jump to \(k+r\) counts intermediate choices by inversions between chosen and unchosen inserted slots. Their polynomial weight is \({k+r-j\brack r}_g\); only the total order of the \(k+r-j\) non-base slots enters. Thus the two basis changes give precisely the scalar blocks displayed above, and may be specialized at any palette length. The factorization of a block follows by taking cyclotomic exponents in the Gaussian factorials:
\[
 {\bf1}_{d\in D}
 =\left\lfloor\frac{k+r-j}{d}\right\rfloor
  -\left\lfloor\frac{k-j}{d}\right\rfloor
  -\left\lfloor\frac r d\right\rfloor\in\{0,1\}\quad(d\ge2).
\]
In particular all factors occur to multiplicity one within the scalar block, even though ramified interactions in its cokernel can create higher primary factors.

For the scalar ring \(\mathbb Z[g]/(Q,g^m-1)\), quotient by \(A_m\) gives the free group \(\mathbb Z[g]/A_m\). Its kernel is exactly the image of multiplication by \(A_m\) on \(\mathbb Z[g]/(B_m,C_m)\), by cancellation in the polynomial domain. The latter quotient is finite because the two monic polynomials are rationally coprime. This isolates the torsion before applying any rational spectral splitting. The two-packet rule now applies to the disjoint cyclotomic sets.

## Actual maps when the palette period changes

For \(m\mid M\), reduction \(g^M=1\to g^m=1\) and reverse transfer by
\(L=(g^M-1)/(g^m-1)\) preserve the common scalar \(Q\). In the torsion presentations above they have especially simple formulas:
\[
 R:\ h\mapsto (A_M/A_m)\,h,\qquad
 U:\ h\mapsto (C_M/C_m)\,h .
\]
Both quotients are polynomials by containment of the corresponding conductor sets. For reduction, a representative \(A_Mh\) has the displayed factor relative to \(A_m\). For transfer, \(A_m L = A_M(C_M/C_m)\). Their composite on the small period is multiplication by \(M/m\), since the product of the two factors is \(L\) and \(L\equiv M/m\bmod(g^m-1)\). These are intrinsic maps on the finite kernels, not chosen splittings of a free lattice.

## Replay

Build the literal weighted insertion matrix and use local modular elimination. Compare to the scalar-packet predictor in 48 cases, covering jumps one through five and palette primes both tame and ramified.


```js

const gcd=(a,b)=>b?gcd(b,a%b):a;
const choose=(n,k)=>{if(k<0||k>n)return 0;let x=1;for(let j=1;j<=k;j++)x=x*(n+1-j)/j;return Math.round(x);};
const phi=n=>{let z=0;for(let i=1;i<=n;i++)if(gcd(i,n)===1)z++;return z;};
const strip=(n,p)=>{while(n%p===0)n/=p;return n;};
const degree=L=>L.reduce((a,b)=>a+phi(b),0);
const repeat=(r,v)=>Array(r).fill(v);
function packets(B,C,p){
 function f(U,V){
  if(!U.length||!V.length)return [];
  if(U.at(-1)<V.at(-1))return f(V,U);
  const A=f(U.slice(0,-1),V);
  return [...repeat(degree(V)-A.length,1),...A.map(x=>x+1)];
 }
 const S=[...B,...C].sort((a,b)=>a-b);
 return [...new Set(S.map(x=>strip(x,p)))].flatMap(b=>f(B.filter(d=>strip(d,p)===b),C.filter(d=>strip(d,p)===b)));
}
function block(n,r,m){
 const Q=Array.from({length:n-1},(_,i)=>i+2).filter(d=>Math.floor(n/d)-Math.floor((n-r)/d)-Math.floor(r/d)===1);
 return [Q.filter(d=>m%d===0),Q.filter(d=>m%d!==0),Array.from({length:m},(_,i)=>i+1).filter(d=>m%d===0&&!Q.includes(d))];
}
const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
function chart(k,r,m){
 const n=2*k+r,D=1<<n,V=Array.from({length:D},(_,i)=>i);
 const S=V.filter(i=>pop(i)===k),H=V.filter(i=>pop(i)===k+r);
 const A=Array.from({length:m*S.length},()=>new Int32Array(m*S.length));
 for(let i=0;i<H.length;i++)for(let j=0;j<S.length;j++){
  const a=S[j],b=H[i];if((a&b)!==a)continue;
  let w=0;for(let t=b^a;t;t&=t-1)w+=pop(a&((t&-t)-1));
  for(let l=0;l<m;l++)A[i*m+(l+w)%m][j*m+l]=1;
 }
 return A;
}
function smith(A,p,H=5){
 let q=p**H,k=0,n=A.length,out=[];
 A=A.map(r=>r.slice());
 for(let e=0;e<H;e++){
  for(;k<n;k++){
   let r=k,c=k,ok=false;
   find:for(let i=k;i<n;i++)for(let j=k;j<n;j++)if(A[i][j]%p){r=i;c=j;ok=true;break find;}
   if(!ok)break;
   [A[r],A[k]]=[A[k],A[r]];for(let i=k;i<n;i++)[A[i][c],A[i][k]]=[A[i][k],A[i][c]];
   let z=1;while(z*A[k][k]%q!==1)z++;
   for(let i=k+1;i<n;i++){
    const f=A[i][k]*z%q;
    if(f)for(let j=k+1;j<n;j++)A[i][j]=(A[i][j]-f*A[k][j]+q*q)%q;
   }
   if(e)out.push(e);
  }
  q/=p;
  for(let i=k;i<n;i++)for(let j=k;j<n;j++)A[i][j]/=p;
 }
 return [n-k,out];
}
let checks=0;
for(const [k,r,m] of [[1,2,3],[1,3,4],[1,4,5],[1,5,6],[2,1,2],[2,2,3],[2,2,4],[2,3,5],[2,3,6],[3,1,3],[3,2,2],[3,3,3]]){
 const A=chart(k,r,m),n=2*k+r;
 for(const p of [2,3,5,7]){
  const E=[];let f=0;
  for(let j=0;j<=k;j++){
   const d=choose(n,j)-choose(n,j-1),[F,B,C]=block(k+r-j,r,m);
   f+=d*degree(F);for(let t=0;t<d;t++)E.push(...packets(B,C,p));
  }
  E.sort((a,b)=>a-b);
  const got=smith(A,p);
  if(JSON.stringify(got)!==JSON.stringify([f,E]))throw Error(JSON.stringify({k,r,m,p,got,f,E}));
  checks++;
 }
}
const [,B,C]=block(6,3,3);
console.log({checks,example:[2,3,5].map(p=>packets(B,C,p).sort((a,b)=>a-b))});

```
