# Marked two-slope overlap recovers a cyclic CRT palette's banks

The [full cyclic-palette loss profile](https://github.com/eliottcassidy2000/math/commit/5178e9f65262e98099d5735076c0ab1133473c3f) determines each bank's autocorrelation but cannot distinguish two non-affinely-equivalent banks modulo 17. A slightly richer observation repairs this. Keep track of which **rows** collide under both of two slopes, but report only their aggregate count in a marked pair of bit banks. This read, together with the scalar loss profile, determines every bank up to an independent translation in its prime alphabet. If the marked bits are discarded and the slopes differ only at the probed coordinate, even these row overlaps still see only autocorrelation.

## What the two-slope query counts

Label a cyclic-copy row $x$ by its own bits $\epsilon_i(x_i)$ and let slope $\lambda$ send it to $x_i-\lambda_i\epsilon_{i+1}(x_{i+1})$. A row can collide only with a row of complementary bits; there is at most one such partner for a given slope. Fix an alphabet $i$ and choose two slope tuples equal at all other coordinates, both using nonzero shifts there. At coordinate $i$ let the shifts be $h,k$. Mark just the two bits $\epsilon_i=1$ and $\epsilon_{i+1}=0$, where bit one at $i$ means membership in $B=B_i$.

The resulting aggregate count of rows colliding under **both** slopes is
\[
 \left(\prod_{j\ne i} C_j(\lambda_j)\right)
2^{k_{\mathrm{dim}}-2}D_B(h,k),\qquad
 D_B(h,k)=|\{x\in B:x+h\notin B,\ x+k\notin B\}|.
\]
Indeed the indicated successor bit makes both complementary partners use forward displacements $h,k$ at $i$. At every other coordinate both displacements are the same, so the crossing count is $C_j$ regardless of the remaining bits. Summing over the unspecified bits gives $2^{k_{\mathrm{dim}}-2}$ identical contributions, where $k_{\mathrm{dim}}$ is the number of alphabets. Marking the entire bit word instead removes that factor. All other factors are positive and already readable from the scalar profile.

For clarity, write $I_B(h)=|B\cap(B-h)|$. Inclusion–exclusion gives
\[
 T_B(h,k)=|\{x:x,x+h,x+k\in B\}|
          =D_B(h,k)-|B|+I_B(h)+I_B(k).
\]
Thus the marked overlap supplies the full ordered triple correlation. If no bits are marked, the $B$ and $B^c$ contributions for either direction add to $|B|-I_B(h)-I_B(k)+I_B(h-k)$, because their triple terms cancel. Summing also over the successor bit doubles that result; the fully unmarked overlap with all other slopes pinned is therefore still a function only of the pair correlations.

## Prime Fourier recovery and a smaller spectral read

The [prime cyclic triple-correlation theorem](https://nyjm.albany.edu/j/2003/9-12.pdf) now applies. Here is the elementary reconstruction argument. Put $f=1_B$, and let $\hat f$ be its discrete Fourier transform. It never vanishes: at frequency zero it is $|B|$, and at a nonzero frequency vanishing would make the nonconstant indicator polynomial a multiple of $1+X+\cdots+X^{p-1}$ by cyclotomic irreducibility. The Fourier transform of $T_B$ is the bispectrum
\[
 \hat f(a)\hat f(b)\hat f(-a-b).
\]
If $g$ is a second bank with the same data, its ratio $R=\hat g/\hat f$ has unit modulus by the pair read. Equality of bispectra implies $R(a+b)=R(a)R(b)$, so it is a character and the second bank is a translate of the first.

In fact, once the pair read is known, keeping only one nonzero Fourier column $b=1$ of the triple read suffices: $R(a+1)=R(a)R(1)$ repeatedly gives the same result. A different fixed nonzero frequency also generates the prime additive cyclic group. This is a compression of the *processed spectral summaries*, not a claim that the same number of raw slope-overlap counts suffices. Conversely translating any bank independently simply relabels its coordinate's rows and projected heights, leaving every aggregate marked or unmarked count unchanged.

## An exact alias split

For $B=\{0,1,2,4,5,11\}$ and $B'=\{0,1,2,4,7,8\}$ in $\mathbb F_{17}$, with second bank $\{0,2\}$ in $\mathbb F_5$, take $h=1,k=4$ and common second slope $1$. The unmarked row overlap is 12 for both palettes. The marked counts are 6 and 4 respectively. The replay checks both formulae across 578 pairs of slopes against the actual finite projections. This is a finite arithmetic inverse, not a new integer coverage theorem.

~~~js
const p=17,q=5,Q=new Set([0,2]), mod=(x,p)=>(x%p+p)%p;
const out=[];
for(const A of [[0,1,2,4,5,11],[0,1,2,4,7,8]]){
 const B=new Set(A), rows=[];
 for(let x=0;x<p;x++)for(let y=0;y<q;y++)rows.push([x,y]);
 function collides(h){
  const H=new Map();
  for(const [x,y] of rows){
   const key=mod(x-h*Number(Q.has(y)),p)+":"+mod(y-Number(B.has(x)),q);
   H.set(key,(H.get(key)??0)+1);
  }
  return ([x,y])=>H.get(mod(x-h*Number(Q.has(y)),p)+":"+mod(y-Number(B.has(x)),q))===2;
 }
 let checks=0,example=null;
 for(let h=0;h<p;h++)for(let k=0;k<p;k++){
   const C=collides(h),D=collides(k);
   const marked=rows.filter(r=>B.has(r[0])&&!Q.has(r[1])&&C(r)&&D(r)).length;
   const U=A.filter(x=>!B.has(mod(x+h,p))&&!B.has(mod(x+k,p))).length;
   if(marked!==2*U)throw Error("marked");
   const I=z=>A.filter(x=>B.has(mod(x+z,p))).length;
   const unmarked=rows.filter(r=>C(r)&&D(r)).length;
   if(unmarked!==4*(A.length-I(h)-I(k)+I(k-h)))throw Error("unmarked");
   if(h===1&&k===4)example={marked,unmarked};
   checks++;
 }
 out.push({checks,example});
}
return out;
~~~
