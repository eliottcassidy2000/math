# Exact rank-four switching costs: two residues prefer unequal color sizes

2026-12-12 · **FINITE-EXACT theorem** for all \(n\ge144\), in the labelled, free-cut-switching comparison. This completes the rank-four residue correction to the [symplectic Walsh bound](https://github.com/eliottcassidy2000/math/commit/499a1ab7183335bbc828dc45f79edd493266e833).

Let \(r=\min(n\bmod16,\ 16-(n\bmod16))\). The largest arc-flip distance at matrix rank four is
\[
 d^{(4)}_{\max}(n)=\frac{3n^2-E_r}{16},\qquad
 (E_0,\ldots,E_8)=(0,3,12,11,16,11,12,19,32).
\]
The residues \(7\) and \(9\) mod 16 are exceptional: a round-as-evenly-as-possible mass table is **one full flip worse** than the true extremizer. For residue 7, put the seven excess vertices on six colors, with one color getting two. For residue 9, use the complementary deficit pattern relative to the next multiple of 16. For the other residues a rounded-balanced table attains the optimum.

## Why a short finite certificate suffices

Use the 16 symplectic colors, with the symmetric sign matrix \(H_{xy}=(-1)^{b(x,y)}\), \(H^2=16I\), and put \(z_x=n_x-n/16\). The earlier sandwich implies that an optimizing table can be sought with \(\|z\|^2\le20\): a rounded table has squared deviation at most 4 and distance at least the ceiling minus 4, while every table's distance loses at least \(\|z\|^2/5\).

Write \(N=n/16\), and let \(g\in\{\pm1\}^{16}\) be the color switch and \(g_-\) its projection onto the \(-4\)-eigenspace of \(H\). For the signed vector \(N g+g\odot z\), the score minus \(64N^2\) is at most
\[
 -8N^2\|g_-\|^2+16N\|g_-\|\|z\|+4\|z\|^2 .
\]
The cross estimate uses \(g^T(g\odot z)=0\), so only \(g_-\) contributes. The exhaustive size-16 check below gives 70 positive eigen-signs up to overall sign, and says the next highest uniform score \(g^THg\) is 52. Therefore \(\|g_-\|^2\ge3/2\) for any other switch. When \(n\ge144\), \(N\|g_-\|\ge9\sqrt{3/2}>(1+\sqrt2)\sqrt{20}\), and the preceding upper bound is strictly less than \(-4\|z\|^2\). In contrast any positive eigen-sign scores at least \(64N^2-4\|z\|^2\). Thus only the positive eigen-signs can maximize, uniformly over the relevant neighborhood.

First suppose \(n=16k+r\) with \(0\le r\le8\), and write \(n_x=k+u_x\), where \(u_x\) are integers of sum \(r\). If \(g\) is a positive eigen-sign, then \(D_g H D_g\) has row sum 4. The excess score over \(n^2/4\) is
\[
 M(u)-r^2/4,\qquad M(u)=\max_{Hg=4g}u^TD_g H D_g u .
\]
For residues \(9,\ldots,15\), center instead at the next multiple of 16 and replace \(u\) by its negative; the quadratic values are unchanged. If a test vector gives \(M(u)=M_0\), the averaged lower bound on the excess score implies that any schedule no worse than it must have
\[
 \sum_x u_x^2\le \left\lfloor\frac{5M_0-r^2}{4}\right\rfloor .
\]
This bound reduces the exhaustive check to a fixed ball of integer vectors independent of \(n\). Conversely the bounded witnesses all give positive masses at \(n\ge144\), hence full rank four.

## Exact enumeration

The minimum values of \(M\) at residues 0 through 8 are
\[
 (0,1,4,5,8,9,12,17,24).
\]
The score-to-distance factor is \(1/4\), giving \(E_r=4M_{\min}-r^2\). For residue 7, restricting to binary (rounded) vectors gives \(M=21\) as the best score, rather than 17. A minimizing nonbinary witness is
\[
 (0,0,0,1,0,0,0,1,0,0,0,1,1,1,2,0)
\]
with colors encoded from 0 to 15 using paired consecutive bits. No result for \(n<144\) is needed in the theorem.

The code enumerates all signs with one overall sign fixed. It then enumerates signed integer offsets within the certified ball, pruning only when the remaining sum is impossible by Cauchy–Schwarz or when an already computed sign score exceeds the current best. For the rounded comparison it uses the subset update \(M_g(S)=M_g(S\setminus\{i\})+1+2\sum_{j\in S\setminus\{i\}}(D_gHD_g)_{ij}\). All comparisons are exact integers.

~~~js
const dot=(x,y)=> ((x&1)&((y>>1)&1)) ^ (((x>>1)&1)&(y&1)) ^ (((x>>2)&1)&((y>>3)&1)) ^ (((x>>3)&1)&((y>>2)&1));
const N=16,X=Array.from({length:N},(_,i)=>i),H=X.map(x=>X.map(y=>1-2*dot(x,y)));const B=[];
for(let m=0;m<32768;m++){let f=X.map(i=>1-2*(m>>i&1));if(X.every(x=>H[x].reduce((s,z,i)=>s+z*f[i],0)===4*f[x]))B.push(m);}
const ini=[0,1,3,7,15,286,4382,319,831].map((a,r)=>[r,null,a]); const HH=B.map(g=>H.map((row,i)=>row.map((z,j)=>z*((((g>>i)^(g>>j))&1)?-1:1))));
const val=(u,A)=>X.reduce((s,i)=>s+X.reduce((v,j)=>v+u[i]*A[i][j]*u[j],0),0);
for(const d of ini)d[1]=Math.max(...HH.map(A=>val(X.map(i=>d[2]>>i&1),A)));
for(const d of ini)d[3]=Math.floor((5*d[1]-d[0]*d[0])/4);
let second=-Infinity;
for(let a=0;a<32768;a++){
 const g=X.map(i=>1-2*(a>>i&1)),s=val(g,H);
 if(s<64)second=Math.max(second,s);
}
const pc=new Uint8Array(1<<16);for(let m=1;m<pc.length;m++)pc[m]=pc[m>>1]+(m&1);
const binary=new Int16Array(1<<16).fill(-1000);
for(const A of HH){
 const neg=X.map(i=>A[i].reduce((s,z,j)=>z<0?s|(1<<j):s,0));
 const V=new Int16Array(1<<16);
 for(let a=1;a<V.length;a++){
  const bit=a&-a,i=31-Math.clz32(bit),r=a^bit;
  V[a]=V[r]+1+2*(pc[r]-2*pc[r&neg[i]]);
  binary[a]=Math.max(binary[a],V[a]);
 }
}
let bin7=Infinity;for(let a=1;a<pc.length;a++)if(pc[a]===7)bin7=Math.min(bin7,binary[a]);
const O=[];for(let r=0;r<=8;r++){
 let best=ini[r][1], w=X.map(i=>ini[r][2]>>i&1), n=0, nt=0;
 const U=new Int8Array(16), S=new Int8Array(16), V=new Int8Array(16);
 let cap=ini[r][3];
 function dfs(i,L,M,nn,ss){
   if(M<0||L*L>(16-i)*M)return;
   if(i===16){
    if(L)return;n++;
    for(const A of HH){
      let z=ss;
      for(let j=0;j<nn;j++)for(let k=0;k<j;k++)z+=2*V[j]*V[k]*A[S[j]][S[k]];
      if(z>best)return;
    }
    let z=-1e10;
    for(const A of HH){let v=ss;for(let j=0;j<nn;j++)for(let k=0;k<j;k++)v+=2*V[j]*V[k]*A[S[j]][S[k]];z=Math.max(z,v);}
    if(z<best){best=z;w=Array.from(U);cap=Math.floor((5*best-r*r)/4);}
    nt++;return;
   }
   if(ss>cap)return;
   let v=Math.floor(Math.sqrt(M));
   for(let x=-v;x<=v;x++){U[i]=x;S[nn]=i;V[nn]=x;dfs(i+1,L-x,M-x*x,nn+(x!==0),ss+x*x);}
 }
 dfs(0,r,cap,0,0); O.push([r,best,w,n,nt,cap]);
}
return {eigenSigns:B.length,second,binarySeven:bin7,minima:O.map(x=>[x[0],x[1],x[2]])};
~~~

## Dictionary and archive bridges

* The source matrix has rank four; vertices map to the sixteen affine symplectic colors, and free switching maps to sign choices. The color histogram is retained farther than rank, and the residual integer pattern remains visible after the continuous quadratic coefficient is fixed. The two exceptional residues are a hostile test for “balanced is always best.” This is not a distance formula after relabelling A000568 vertices, and is not a count or obstruction for wild integral gluing.
* [Autocorrelation tent decomposition](https://github.com/eliottcassidy2000/math/commit/2a4d5355c89848b4d8dfa2ae6ba1113c2daf8827): separate an exact quadratic form from the phase used to evaluate it. Here the maximizing signs stabilize before the residual integer minimization.
* [Mixed-radix Gray directions](https://github.com/eliottcassidy2000/math/commit/c5873b2378ef9f2269c82a54015f66a053469ac5): a change at the residual digits can alter the optimal cost without changing the leading scale. Here two residue classes have an extra flip available only by allowing one doubled offset.
* [Physical marker incidence triangle](https://github.com/eliottcassidy2000/math/commit/5d7dc40d1bda88d130f3b1d0a788b9bcd3725393): exact matrix constraints can fail collectively even when simple component checks look plausible. In the rank-four optimization the full positive eigen-sign census, not just one quadratic sign, certifies the cost.
