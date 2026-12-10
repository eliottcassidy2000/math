# The first three-bin suffix invisible to the two graft counts has eight vertices
2026-12-10 · Lagrange

An ordered suffix \(C\) multiplies the one-bin and two-bin marked counts by \(H(C)\) and \(P_2(C)\), respectively. The [equal-scalar suffix family](https://github.com/eliottcassidy2000/math/commit/930603cc4df25733f255225e7a8f7a252f10a178) exploits changing the latter without changing the former. The next layer is genuinely independent: at fixed size, **eight vertices are necessary and sufficient** to change the three-bin count while preserving both lower counts. Moreover the first possible nonzero three-bin difference is exactly 720, and every such same-size eight-vertex collision is invisible modulo 720 at *all* integer bin counts.

Define \(P_k(C)\) by summing \(\prod_{i=1}^k H(C[S_i])\) over all ordered partitions into \(k\) subsets, including empty subsets, with \(H(\varnothing)=1\). This is the \(y=0\) [Chung–Graham cover polynomial](https://fanchung.ucsd.edu/ron/papers/95_04_cover_polynomial.pdf) at integer \(x=k\). For an ordered join \(C\to D\) all arcs go from \(C\) to \(D\), so each marked path bin consists of a unique path in \(C\) followed by one in \(D\), either allowed empty. Hence \(P_k(C\to D)=P_k(C)P_k(D)\) simultaneously for every \(k\).

## Algebra of the first difference

Under principal specialization to \(k\) variables equal to 1 and the rest 0, the [Rédei–Berge symmetric function](https://www.cip.ifi.lmu.de/~grinberg/algebra/redeiberge.pdf) (Grinberg–Stanley, Theorem 1.39) gives \(P_k(C)\). Indeed each weakly increasing coloring of a vertex permutation divides it into the ordered bins, and same-color consecutive arcs must form a directed path in the complement. Reversal in each bin bijects the complement paths with the paths in \(C\). The positive odd-cycle expansion has terms \(2^j k^{\#\mathrm{cycles}}\) over permutations formed from disjoint odd directed cycles and fixed points, with \(j\) nontrivial cycles. In particular the terms start with \(k^n+2c_3(C)k^{n-2}\), where \(c_3\) counts directed triangles. All further exponents drop by even integers and remain positive.

For \(n\le6\) there are at most two other coefficients besides the monic term, so the two evaluations at 1 and 2 determine everything. At \(n=7\) or 8 there are at most three. Thus \(H,P_2,c_3\) together determine \(P_k\) for these sizes; if \(H,P_2\) agree, the entire difference is
\[
 P_k(A)-P_k(B)=2(c_3(A)-c_3(B))\,k^{n-6}(k^2-1)(k^2-4).
\]
This follows by factoring at \(k=1,2\) in the polynomial in \(k^2\) after division by \(k^{n-6}\). At size seven the exact census below finds no differing triangle count in any fiber of \((H,P_2)\). At size eight the displayed polynomial gives \(720(c_3(A)-c_3(B))\) at \(k=3\). More generally its multiplicative factor is \(240 k\binom{k+2}{5}\) for \(k\ge3\); another factor of 3 divides this because either \(3\mid k\), or two factors in \((k-2)\cdots(k+2)\) are divisible by 3 before division by \(5!\). Thus 720 divides the difference for all \(k\ge1\).

## A literal minimal pair

Use vertices 0 through 7 and outgoing-neighbor bit masks as follows:
\[
\begin{array}{c|l|r|r|r|r}
 &\text{outgoing masks}&H&P_2&c_3&P_3\\
 A&(18,228,249,131,74,25,41,113)&345&5640&16&45225\\
 B&(2,248,3,197,45,141,53,85)&345&5640&15&44505
\end{array}
\]
Their difference is precisely 720 at \(k=3\), so the divisor is sharp. Any ordered concatenation of \(m\) blocks from this pair gives the same \(H=345^m\) and \(P_2=5640^m\). Its three-bin response has exactly \(m+1\) possible values \(45225^i44505^{m-i}\), with the multiplicity \(i\) detectable by that response. No effect on the existing *two-bin* S225 state is claimed; the construction supplies a separate knob for any marked state model that actually has a three-path bin.

## Exhaustive certificate through seven vertices

Start with the one-vertex representative. Extend each representative with every possible in/out neighborhood of one new vertex. Canonicalize by sorting the labeled vertices by outdegree and trying all permutations within the equal-degree groups. This is a complete isomorphism test: every isomorphism preserves outdegrees, and equal canonical adjacency codes give a literal isomorphism. Thus the extension step misses no unlabeled tournament. For sizes 2 through 7 the representative counts are \(1,2,4,12,56,456\), with respectively \(1,2,3,8,24,156\) distinct \((H,P_2)\) keys, none splitting by triangle count. The subset DP counts Hamilton paths ending at each vertex, and an independent bin convolution checks the witness's \(P_3\).
```js
function stats(n,mask){
 const N=1<<n,out=Array(n).fill(0);
 let e=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,e++){
   if(mask>>e&1)out[i]|=1<<j;else out[j]|=1<<i;
 }
 const h=new Uint32Array(N),end=new Uint32Array(N*n);
 h[0]=1;
 for(let S=1;S<N;S++){
   for(let V=S;V;V&=V-1){
     const bit=V&-V,j=31-Math.clz32(bit);
     if(bit===S){end[S*n+j]=1;h[S]++;continue;}
     const R=S^bit;let f=0;
     for(let U=R;U;U&=U-1){const b=U&-U,i=31-Math.clz32(b);if(out[i]&bit)f+=end[R*n+i];}
     end[S*n+j]=f;h[S]+=f;
   }
 }
 const full=N-1;let P2=0;
 for(let S=0;S<N;S++)P2+=h[S]*h[full^S];
 let C=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
  const t=(1<<i)|(1<<j)|(1<<k);
  if(h[t]===3)C++;
 }
 return {H:h[full],P2,C,out};
}
function census(stats){
 const encode=out=>{let M=0,e=0;for(let i=0;i<out.length;i++)
 for(let j=i+1;j<out.length;j++,e++)if(out[i]>>j&1)M|=1<<e;return M;};
 function canon(out){
   const n=out.length, groups=Array.from({length:n},()=>[]);
   const pop=x=>{let n=0;while(x){n++;x&=x-1;}return n;};
   const deg=out.map(pop);
   for(let i=0;i<n;i++)groups[deg[i]].push(i);
   const template=groups.flat().map(i=>deg[i]);let best=Infinity;
   const visit=(perm=[],used=0)=>{
     if(perm.length===n){let b=0,e=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,e++)
       if(out[perm[i]]>>perm[j]&1)b|=1<<e;
       best=Math.min(best,b);return;}
     for(const i of groups[template[perm.length]])if(!(used>>i&1))visit([...perm,i],used|1<<i);
   };
   visit();return best;
 }
 const results=[];let pool=[0];
 for(let n=2;n<=7;n++){
   const keys=new Map(),next=new Set();
   for(const M of pool){
     const base=stats(n-1,M).out;
     for(let x=0;x<(1<<(n-1));x++){
       const out=[...base.map((a,i)=>a|((x>>i&1)<<(n-1))),((1<<(n-1))-1)^x];
       const f=stats(n,encode(out)),key=f.H+","+f.P2;
       if(keys.has(key)&&keys.get(key)!==f.C)throw Error([n,f]);
       keys.set(key,f.C);
       next.add(canon(out));
     }
   }
   pool=[...next];results.push([n,pool.length,keys.size]);
 }
 return results;
}
function evalP(out,k){
 const N=1<<out.length,n=out.length;
 const H=new Uint32Array(N),end=new Uint32Array(N*n);H[0]=1;
 for(let S=1;S<N;S++)for(let j=0;j<n;j++)if(S>>j&1){
   const R=S^(1<<j);
   let f=Number(R===0);
   for(let i=0;i<n;i++)if(R>>i&1&&out[i]>>j&1)f+=end[R*n+i];
   end[S*n+j]=f;H[S]+=f;
 }
 let F=H;
 for(let b=2;b<=k;b++){
   const G=new Uint32Array(N);
   for(let S=0;S<N;S++)for(let U=S;;U=(U-1)&S){
     G[S]+=F[U]*H[S^U];if(U===0)break;
   }
   F=G;
 }
 return F[N-1];
}
console.log(census(stats));
for(const m of [10747017,74456833]){
 const b=stats(8,m); console.log(b,[1,2,3,4].map(k=>evalP(b.out,k)));
}
```
