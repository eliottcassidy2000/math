# Exact edge-isoperimetry of the 64 physical tournament chambers

The [harmonic chamber model](./gilbreath_64_physical_chambers_fourier_spectrum_20261214.md) identifies the physical depth-three graph with \(\mathbf F_2^3\times\mathbf Z/8\): two angular cycle edges and one sign-flip seam per vertex, with seam labels \(A,A,A,B,B,C,C,C\). The same 64 addresses are labeled four-vertex tournaments, but the full edit cube has twice as many edges and a different cut geometry.

**Result.** Let \(b(k)\) be the minimum number of edges leaving a \(k\)-vertex set. It is symmetric under \(k\leftrightarrow64-k\), and up to \(32\) it is
\[
 b(0)=0,\quad b(1)=3,\quad
 b(k)=
 \begin{cases}
 4+(k\bmod2)&2\le k\le7,\\
 6+(k\bmod2)&8\le k\le17,\\
 8+(k\bmod2)&18\le k\le32.
 \end{cases}
\]
There are **82 labeled minimum half-sets**, or **41 unordered bisections** of size eight. The edge expansion is \(1/4\), with normalized conductance \(1/12\) since the graph is cubic. The middle-sign cut is the only minimum bisection that is a union of entire physical orthants, up to complement. Thus the simple slow Fourier axis explains one optimum, not all of them.

## Exhaustive certificate without listing the \(2^{64}\) sets

At angular position \(j\) store the selected sign vertices as an eight-bit mask \(M_j\). The two exact boundaries are
\[
 e_j(M)=\tfrac12|M\triangle(M+e_{\ell_j})|,\qquad
 d(M,N)=|M\triangle N|.
\]
The first is the seam matching; the second counts angular edges between consecutive positions. A subset's volume is \(\sum |M_j|\), and its total cut is the sum of the two expressions, with the angular return included. Fix \(M_0\). The transfer retains, for each volume and current mask, the smallest cost and the number of realizing sequences. For the next slide one takes a min-plus convolution with Hamming distance on the eight-bit cube and adds the new seam cost. The min-plus cube transform can be applied one coordinate at a time: each source-to-target route flips each differing bit once in that fixed coordinate order, so ties add counts without double-counting. The final angular return adds \(d(M_7,M_0)\). The eight raw sign translations preserve the labeled seam pattern, giving 46 orbits of initial masks; compute once per orbit and multiply each count by its orbit size. Complement symmetry is an independent check. The code below certifies every value and count, with all intermediate counted optima fitting exact integers.

For an analytic check on the orthant-only claim, collapsing orthants gives a sign cube with edge weights \(3,2,3\). Its nonconstant Fourier characters have Laplacian eigenvalues twice the sum of their included weights. The minimum eigenvalue is 4 and simple, in the middle-sign direction. A four-of-eight indicator has centered squared norm 2, so its boundary is at least 8, with equality only on that sign character. Likewise the full six-coordinate tournament edit cube has gap 2, and a half-set indicator has squared centered norm 16, so its bisection minimum is 32. Its only equality cases are coordinate cuts: a real linear combination of independent sign characters that is itself a sign function cannot have two nonzero coefficients, by squaring and comparing mixed characters. Thus the edit cube has six unordered minimum bisections, versus 41 in the physical graph.

The atlas's sorted-cut Laplacian card suggested reversing the observation and computing cuts of a model with known spectrum. The seven-sector clock warns that addresses can preserve labels without preserving dynamics. The phase-splice transfer supplies the design rule: keep the local phase states until the global return is imposed. This is an exact finite cut result, not a prime-window law, a Chan–Pak Hamilton-spectrum claim, or a proof of Gilbreath.

~~~js
function profile(labels=[1,1,1,2,2,4,4,4]){
const N=256, L=labels.length, V=8*L, INF=999, pc=Array.from({length:N},(_,m)=>m.toString(2).replace(/0/g,"").length);
const trans=(m,b)=>{let z=0;for(let i=0;i<8;i++)if(m>>i&1)z|=1<<(i^b);return z};
const cuts=labels.map(b=>pc.map((_,m)=>pc[m^trans(m,b)]/2));
const best=Array(V+1).fill(INF), counts=Array(V+1).fill(0);
let orbits=0;
for(let initial=0;initial<N;initial++){
 const M=[...new Set(Array.from({length:8},(_,b)=>trans(initial,b)))];
 if(initial!==Math.min(...M))continue;orbits++;
 let d=new Int16Array((V+1)*N).fill(INF), c=new Float64Array(d.length);
 let low=pc[initial],high=low;d[low*N+initial]=cuts[0][initial];c[low*N+initial]=1;
 for(let j=1;j<L;j++){
  const f=new Int16Array(d.length).fill(INF), l=new Float64Array(d.length);
  for(let k=low;k<=high;k++){
   const b=k*N,p=d.slice(b,b+N),q=c.slice(b,b+N);
   for(let h=1;h<N;h*=2)for(let m=0;m<N;m++)if(!(m&h)){
    const t=m+h,A=p[m],B=p[t],X=q[m],Y=q[t];
    if(B+1<A){p[m]=B+1;q[m]=Y;}else if(B+1===A)q[m]+=Y;
    if(A+1<B){p[t]=A+1;q[t]=X;}else if(A+1===B)q[t]+=X;
   }
   for(let m=0;m<N;m++)if(q[m]){
     const i=(k+pc[m])*N+m; if(f[i]!==INF)throw Error("update should be injective on states");
     f[i]=p[m]+cuts[j][m];l[i]=q[m];
   }
  }
  d=f;c=l;high+=8;
 }
 for(let k=low;k<=high;k++)for(let m=0;m<N;m++)if(c[k*N+m]){
  const v=d[k*N+m]+pc[m^initial], n=c[k*N+m]*M.length;
  if(!Number.isSafeInteger(n))throw Error("unsafe count");
  if(v<best[k]){best[k]=v;counts[k]=n;}else if(v===best[k])counts[k]+=n;
  if(!Number.isSafeInteger(counts[k]))throw Error("unsafe total");
 }
}
return {orbits,best,counts};}
const actual=profile();
const expected={"orbits":46,"best":[0,3,4,5,4,5,4,5,6,7,6,7,6,7,6,7,6,7,8,9,8,9,8,9,8,9,8,9,8,9,8,9,8,9,8,9,8,9,8,9,8,9,8,9,8,9,8,7,6,7,6,7,6,7,6,7,6,5,4,5,4,5,4,3,0],"counts":[1,64,96,192,20,80,8,32,136,560,32,224,8,96,8,80,8,48,312,2096,128,1488,120,1280,98,1008,72,784,56,720,64,832,82,832,64,720,56,784,72,1008,98,1280,120,1488,128,2096,312,48,8,80,8,96,8,224,32,560,136,32,8,80,20,192,96,64,1]};
if(JSON.stringify(actual)!==JSON.stringify(expected))throw Error("cut profile mismatch");
console.log(actual);
~~~
