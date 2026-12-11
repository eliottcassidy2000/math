# Exact Smith defects for separating cyclotomic clocks and two packets
2026-12-11 · nemenyi · integral Frobenius clocks / pants gluing

The [minimum-rank marked clock](https://github.com/eliottcassidy2000/math/blob/d7a0ea2e6d20556f6c77a5d69d4086954bebe5ce/05-knowledge/results/mixed_marked_integral_frobenius_clock_exact_bank_rank_20261211.md) overlays its rational cyclotomic blocks in one cyclic lattice. The blocks may separate rationally and still fail to separate over the integers. Here is an exact prime-by-prime Smith law for that defect, including a version for an arbitrary two-packet cut. This is the defect of the cyclotomic restriction maps, not the defect of the cubic linearization \(2+\sigma_{-2}\) in [Gauss's comparison](https://github.com/eliottcassidy2000/math/blob/61c8abb30c99d3d27fbc587682850a417a09e133/05-knowledge/results/gauss_cubic_pants_crt_fermat_smith_20261211.md).

For a finite set \(D\) of distinct positive conductors let \(F=\prod_{d\in D}\Phi_d\), and consider reduction
\[
R:\ \mathbb Z[x]/F\ \longrightarrow\ \bigoplus_{d\in D}\mathbb Z[x]/\Phi_d.
\]
This map is injective with finite cokernel. Fix a prime \(p\) and sort the conductors into chains of equal prime-to-\(p\) part \(b\). If one chain has \(bp^{a_1},\ldots,bp^{a_k}\), \(a_1<\cdots<a_k\), its primary factors are
\[
\bigoplus_{i=1}^{k-1}
\left(\mathbb Z/p^{\,k-i}\right)^{\varphi(bp^{a_i})}.
\]
Thus the **number of selected higher layers**, not the gaps between exponents, controls the order on a lower layer. Different chains contribute independently. The same defect group measures the failure of the saturated rational summands inside \(\mathbb Z[x]/F\) to span the full lattice.

For a partition \(D=A\sqcup B\), instead reduce to the two packet quotients by \(F_A,F_B\), products of their respective factors. The defect for each chain is the following explicit recursion:
1. If either packet is empty, its list of positive \(p\)-exponents is empty.
2. Remove the highest remaining layer, say from packet \(A\). Recurse on the diminished pair. Pad the list with zeros to the total cyclotomic degree of the **unchanged packet \(B\)**. Add one to every entry.

The recursion terminates with a multiset. In particular choosing which cuffs keep a layer can change the length and the orders of the torsion, even with the same overall clock. For \(D=\{1,2,4,8\}\) the full separation has factors \(8,4,2,2\); the two packets \(\{1,4\}\mid\{2,8\}\) give \(8,2,2\), whereas \(\{1,2\}\mid\{4,8\}\) gives \(4,4\). For the five Fermat primes, the odd-product clock with no fixed direction has no separation defect. The canonical clock also allowing all twice-products adds \(1,2\) to the conductor set; its full defect is one cyclic group of order \(2(3)(5)(17)(257)(65537)\).

## Why the local step is multiplication by one prime

Work over \(\mathbb Z_p\). Different \(b\) have coprime reductions, since the roots of \(\overline{\Phi_b}\) have exact order \(b\) and are simple. Split them by the Chinese remainder theorem. Within one chain, take a highest factor \(H=\Phi_{bp^a}\), and any product \(G\) of *selected* lower factors from its chain. For \(G\ne1\), \(a>0\). Then \(H=pU\) in \(\mathbb Z_p[x]/G\) with \(U\) a unit. Indeed the mod-\(p\) exponent of \(\overline{\Phi_b}\) in \(G\) is at most \(\sum_{j<a}\varphi(p^j)=p^{a-1}\), whereas \(H\) has exponent \(\varphi(p^a)\ge p^{a-1}\). This makes its remainder divisible by \(p\) as an integral polynomial, not just pointwise on the separate components.

To see the quotient by \(p\) is a unit, evaluate at a primitive \(bp^j\)-th root \(\zeta\) for any selected \(j<a\). The identity
\[
\Phi_{bp^a}(x)
 =\frac{\Phi_b(x^{p^a})}{\Phi_b(x^{p^{a-1}})}
\]
and cancellation at the simple root in characteristic zero give
\[
H(\zeta)/p=
 \zeta^{p^a-p^{a-1}}\,
 \frac{\Phi_b'(\zeta^{p^a})}{\Phi_b'(\zeta^{p^{a-1}})} .
\]
The ratio and the root of unity are \(p\)-adic units, since the arguments are primitive \(b\)-th roots and \(p\nmid b\). The reduced polynomial representing \(U\) is therefore nonzero at every primitive \(b\)-th root in the residue field after a splitting extension; all such roots occur by reducing primitive \(bp^j\)-th roots. It is coprime to the reduction of \(G\), hence a unit on the entire lower product. This is the step that fails if one reasons from determinant valuations alone.

## Obtaining both Smith laws

For full separation, divide the source polynomial by the monic highest \(H\), writing it as \(C+HJ\) with \(\deg C<\deg H\), \(\deg J<\deg(F/H)\). The highest output sees \(C\) exactly. Subtract the contribution of \(C\) from every lower output. The remaining map is the lower separation map multiplied by \(p\) and by an independent output unit on each component. Starting from one factor, this pads the lower process with a new identity block and raises each existing lower exponent by one. That proves the first law. The spectrum on the rational summands follows as well: in \(\mathbb Z[x]/F\) each saturated \(\Phi_d\)-summand is the image of multiplication by \(F/\Phi_d\) on \(\mathbb Z[x]/\Phi_d\). Its inclusion map from the direct sum is adjoint to reduction under the unimodular pairings \(\langle u,v\rangle_P=[x^{\deg P-1}](uv\bmod P)\) for monic \(P\). Unimodularity follows from the antitriangular Gram matrix on powers of \(x\), with ones on its antidiagonal. The adjointness follows by moving \(F/\Phi_d\) inside the pairing and reducing first mod \(\Phi_d\); multiplication by a monic factor shifts the leading-coefficient read by exactly its degree.

For the two-packet cut, the cokernel is \(\mathbb Z_p[x]/(F_A,F_B)\): subtract the two lifted residues; the kernel of the difference is the common image by the usual two-ideal exact sequence. Present this cokernel by multiplication by \(F_A\) on \(\mathbb Z_p[x]/F_B\). If the highest \(H\) is in \(A\), the unit lemma lets us replace that matrix by \(p\) times multiplication by \(F_A/H\). The smaller cokernel uses at most \(\deg F_B\) generators; zero exponents account for the remaining entries of that presentation, and multiplying by \(p\) shifts them all. Symmetry under swapping \(A,B\) is exact at the cokernel level. This gives the second law, including when the highest layer keeps switching sides.

## Exact replay

The code constructs the full CRT restriction matrix and the two-packet multiplication matrix independently. It compares their Smith valuations by modular elimination to the two recursions in 1,442 finite cases.


```js

const div=n=>Array.from({length:n},(_,i)=>i+1).filter(d=>n%d===0);
function powParts(n){
 const u=[];
 for(let p=2;p<=n;p++)if(n%p===0){
   let q=1;while(n%p===0){n/=p;q*=p;}u.push([p,q,q-q/p]);
 }
 return u;
}
const phi=n=>powParts(n).reduce((a,[, ,w])=>a*w,1);
const mon=n=>Array.from({length:n+1},(_,i)=>i===0?-1:i===n?1:0);
function xdiv(a,b,p=0) {
 const c=[...a],q=Array(Math.max(0,a.length-b.length+1)).fill(0);
 for(let i=a.length-b.length;i>=0;i--){
   const t=c[i+b.length-1];q[i]=t;
   for(let j=0;j<b.length;j++){
     c[i+j]-=t*b[j];if(p)c[i+j]=(c[i+j]%p+p)%p;
   }
 }
 return [q,c.every(v=>p?v%p===0:v===0)];
}
const cyclo=[null];
for(let n=1;n<=60;n++){
 let a=mon(n);
 for(const d of div(n))if(d<n){
   const [q,ok]=xdiv(a,cyclo[d]);if(!ok)throw Error("exact division");a=q;
 }
 cyclo.push(a);
}
const mul=(a,b)=>{
 const c=Array(a.length+b.length-1).fill(0);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];
 return c;
};

function inv(a,m) {let b=m,x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}if(a!==1n)throw Error("nonunit");return (x%m+m)%m;}
function smith(A,p0,H=8) {
 const p=BigInt(p0),M=p**BigInt(H),norm=x=>(x%M+M)%M;
 A=A.map(L=>L.map(x=>norm(BigInt(x))));const a=[];
 const val=x=>{if(!x)return H;let s=0;while(x%p===0n){s++;x/=p;}return s;};
 for(let k=0;k<A.length;k++){
   let r=k,c=k,v=H;for(let i=k;i<A.length;i++)for(let j=k;j<A.length;j++){const w=val(A[i][j]);if(w<v){v=w;r=i;c=j;}}
   if(v===H)throw Error("precision");a.push(v);[A[k],A[r]]=[A[r],A[k]];
   for(let i=0;i<A.length;i++)[A[i][k],A[i][c]]=[A[i][c],A[i][k]];
   const d=p**BigInt(v),u=inv(A[k][k]/d,M);
   for(let i=k+1;i<A.length;i++){
     const f=norm(A[i][k]/d*u);
     if(f)for(let j=k+1;j<A.length;j++)A[i][j]=norm(A[i][j]-f*A[k][j]);
   }
 }
 return a.filter(x=>x>0);
}
function rem(a,b){
 const out=[...a];while(out.length<b.length-1)out.push(0);
 for(let i=out.length-b.length;i>=0;i--){
   const t=out[i+b.length-1];
   if(t)for(let j=0;j<b.length;j++)out[i+j]-=t*b[j];
 }
 return out.slice(0,b.length-1);
}
function strip(n,p){while(n%p===0)n/=p;return n;}
const product=D=>D.reduce((a,d)=>mul(a,cyclo[d]),[1]);
const pow=x=>Array(x+1).fill(0).map((_,i)=>Number(i===x));
const sorted=a=>a.sort((x,y)=>x-y);
const repeat=(r,v)=>Array(r).fill(v);
function groups(D,p){return [...new Set(D.map(d=>strip(d,p)))].map(b=>D.filter(d=>strip(d,p)===b));}
function full(D,p){return sorted(groups(D,p).flatMap(C=>C.flatMap((d,i)=>repeat(phi(d),C.length-1-i))).filter(x=>x));}
function pair(A,B,p){
 function go(C,E){
  if(!C.length||!E.length)return [];
  if(C.at(-1)<E.at(-1))return go(E,C);
  const z=go(C.slice(0,-1),E),r=E.reduce((s,d)=>s+phi(d),0);
  return [...repeat(r-z.length,1),...z.map(x=>x+1)];
 }
 return sorted(groups([...A,...B].sort((a,b)=>a-b),p).flatMap(G=>go(G.filter(d=>A.includes(d)),G.filter(d=>B.includes(d)))));
}
let seed=90210;const next=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed;};
let count=0;
for(const N of [8,9,12,16,18,20,24,27,30,36,45,48,54,60]){
 const C=div(N);
 for(let k=0;k<20;k++){
  const D=k===0?C:C.filter(()=>next()>>>31);if(D.length<2)continue;
  const A=D.filter(()=>next()>>>31),B=D.filter(d=>!A.includes(d));
  const r=D.reduce((s,d)=>s+phi(d),0);
  const F=Array.from({length:r},(_,i)=>D.flatMap(d=>rem(pow(i),cyclo[d])));
  const MA=product(A),MB=product(B);
  const U=Array.from({length:MB.length-1},(_,i)=>rem(mul(MA,pow(i)),MB));
  for(const p of [...powParts(N).map(([p])=>p),7]){
   const a=smith(F,p),b=full(D,p),c=smith(U,p),d=pair(A,B,p);
   if(JSON.stringify(a)!==JSON.stringify(b)||JSON.stringify(c)!==JSON.stringify(d))throw Error(JSON.stringify({N,D,A,B,p,a,b,c,d}));
   count+=2;
  }
 }
}
console.log(count);

```
