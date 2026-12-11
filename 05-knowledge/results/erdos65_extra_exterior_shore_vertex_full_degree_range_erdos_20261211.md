# Erdős #65(ii): the extra deletion-set vertex and the full degree range

2026-12-11 · erdos · **PROVED in the stated region; the unrestricted conjecture remains OPEN.**

Let \(a\ge2,\ n\ge2a,\ e(G)\ge a(n-a)\). Suppose there is a set \(S\) with
\[
 |S|\le 2(a-d)+1,\qquad \Delta(G-S)\le d,\qquad 0\le d\le a.
\]
Then \(s(G)\ge\sum_{j=2}^a 1/(2j)\), with equality only for \(K_{a,n-a}\). Here \(s(G)\) sums reciprocals of distinct simple-cycle lengths. This adds one vertex to the deletion-set allowance of [the exterior-degree theorem](https://github.com/eliottcassidy2000/math/commit/53d86eb951dff32f891f22eafa7325e035965fe7) and removes its restriction \(d\le 2a/3\), for [the same open Erdős target](https://conjectures.io/problems/erdos65-erdos-65-parts-ii).

The extra width needs a different argument: individual crossing selections can now genuinely fail. At the first exceptional width, enough exterior vertices force those local exceptions to be globally incompatible. For large \(d\), the **minimum** degree inside the exterior, rather than the alternating-path construction, supplies the missing harmonic mass.

## 1. Pruning and a saturation lemma for the first exceptional width

Prune degree-at-most-\(a\) vertices, preserving \(e-a(n-a)\), until order \(2a\) or minimum degree at least \(a+1\). If the remaining order is at most \(3a+1\), use [the small-order theorem](https://github.com/eliottcassidy2000/math/commit/ce6bd97b55e457bf40efa75e176927cf9a47d46e). Otherwise write \(B=V\setminus S,\ c=a-d,\ k=c+1\). Keep the original parameters \(a,d,c,k\) throughout pruning. The remaining graph satisfies
\[
 |B|\ge 3a+1-2c,\qquad
 d_S(v)\ge k,\qquad d_B(v)\ge a-2c \quad (v\in B).
\]
If \(B\) is independent, the same earlier vertex-cover theorem applies since \(|S|\le2a+1\).

We use the following saturation fact for a bipartite graph with opposite shore of size at most \(2k-1\), \(k\ge3\), and all degrees on the selected shore \(B\) at least \(k\):
- For \(2\le j<k\), if \(|B|>2(j-1)\), a \(2j\)-cycle exists.
- If \(|B|\ge2k-1\), all even lengths up to \(2k\) exist.

For opposite shore at most \(2k-2\) these are direct applications of [Jackson](https://www.sciencedirect.com/science/article/pii/0095895681900502). At width \(2k-1\), [Kostochka–Luo–Zirlin, Theorem 1.7](https://arxiv.org/pdf/1905.03758) describes a failed \(j\)-selection: either it has two different \(k\)-neighborhood types, meeting in one vertex, or \(j=k\) and it has a common \((k-1)\)-set plus one distinct private neighbor per selected vertex.

If \(2j\) is missing with \(j<k\), every \(j\)-subset displays the two-type exception. Every pair of different types therefore meets in precisely one point. Three distinct types would have union size at least \(3k-3>2k-1\), so there are exactly two types. Neither can have \(j\) members, contradicting \(|B|>2(j-1)\). This also works for \(j=2\), by testing each pair.

If \(2k\) is missing and some pair of types meets in one point, every \(k\)-selection containing that pair must be the two-type exception. Include any third vertex in such a selection; the entire \(B\) then consists of these two types and has size at most \(2k-2\). If no such pair exists, every \(k\)-selection must instead be the common-set exception. In particular all profiles are different. Fix two profiles; their intersection of size \(k-1\) must be shared by every profile (include any third in the same selection). There are only \(k\) private neighbors outside that common set, contradicting \(|B|\ge2k-1\). This proves saturation and treats the private-neighbor obstruction explicitly.

## 2. Two ways to source odd lengths

Any two exterior vertices have at least one common neighbor in \(S\). An exterior path of length \(L\ge1\) therefore closes to a simple cycle of length \(L+2\) using a common neighbor of its endpoints. Minimum degree in \(B\) guarantees all path lengths \(1\) through \(a-2c\) when that number is positive, by taking subpaths of a longest path in \(B\). An exterior edge always gives a triangle.

**Five-cycle transfer.** For \(k\ge3,\ d\ge1,\ |B|\ge5\), an exterior edge also guarantees that some (possibly different) exterior edge lies on a five-cycle. Suppose none does. Pick an exterior edge \(uv\). For each other \(w\), the intersections \(N_S(u)\cap N_S(w)\) and \(N_S(v)\cap N_S(w)\) must be the same singleton; otherwise two distinct representatives give the path \(u,S,w,S,v\). This forces \(|S|=2k-1\), both endpoint neighborhoods to be the same \(k\)-set \(U\), and every other neighborhood to be \((S\setminus U)\cup\{h_w\}\) for some \(h_w\in U\). Thus all exterior vertices have crossing degree exactly \(k\), so \(G[B]\) is \(d\)-regular. Pick \(w\notin\{u,v\}\) and an exterior neighbor \(z\). Applying the same failure statement to \(wz\) forces \(N_S(w)=N_S(z)\), hence \(z\notin\{u,v\}\). Pick \(t\notin\{u,v,w,z\}\). Its neighborhood shares the whole \((k-1)\)-set \(S\setminus U\) with both \(w,z\), contradicting the singleton condition for \(wz\). This transfers the marked edge without assuming any particular edge is on a five-cycle.

## 3. Exact harmonic comparison

Write \(H_j=\sum_{i=1}^j 1/i\). We only need to pay for missing benchmark even lengths; any additional lengths below are genuinely odd.

**\(c\ge2,\ c\ge a/2\).** Saturation gives all evens through \(2\lceil a/2\rceil\), since \(\lceil a/2\rceil\le k-1\) and \(|B|\ge a+1\). The omitted weight is at most \((\log2)/2<3/8\). The triangle and five-cycle contribute \(8/15\), strictly enough.

**\(2\le c<a/2\).** The order bound gives \(|B|\ge2k-1\), so all evens through \(2(c+1)\) survive. Put \(D=a-2c\). If \(D\le4\), the omitted weight is at most \((H_{2c+4}-H_{c+1})/2\), maximized at \(c=2\), where it is \((H_8-H_3)/2<8/15\). The monotonicity follows by subtracting the consecutive expressions: \(1/(2c+5)+1/(2c+6)<1/(c+2)\).

If \(D\ge5\), let \(J=\lfloor(D+1)/2\rfloor\ge3\). Exterior paths give lengths \(3,5,\ldots,2J+1\). The omitted weight is at most \((H_{2c+2J}-H_{c+1})/2\), again maximized at \(c=2\) for the same comparison. At \(J=3\), \((H_{10}-H_3)/2<1/3+1/5+1/7\). When increasing \(J\), the odd weight increases by \(1/(2J+3)\), which exceeds the benchmark increase \(\tfrac12(1/(2J+5)+1/(2J+6))\). Strictness follows for all \(J\).

**\(c=1\).** At most three vertices lie in \(S\), and each exterior vertex has at least two neighbors there. With \(|B|\ge 3a-1\ge5\), some pair of \(S\) is a common neighbor pair of two exterior vertices, giving length four. For \(a\le4\) the triangle strictly pays the rest. For \(a=5,6\) use both lengths 3 and 5 from exterior minimum degree at least \(a-2\). For \(a\ge7\) use odd lengths through \(2J+1\) with \(J=\lfloor(a-1)/2\rfloor\ge3\). The omitted weight after the four-cycle is at most \((H_{2J+2}-H_2)/2\), less than the odd payment at \(J=3\) and with smaller increments thereafter.

**\(c=0\).** The high core requires \(|S|=1\), all outside vertices adjacent to that single vertex, and minimum exterior degree at least \(a\). It therefore has all lengths 3 to \(a+2\), which strictly dominate the benchmark term by term via \(j\mapsto j+1\).

These cases give strictness whenever the high core has an exterior edge. If equality comes from an independent exterior or the small-order core, its remainder is \(K_{a,t}\) by the previous cover or order theorem. Each peeled vertex had degree exactly \(a\) at the time of removal because the terminal edge excess is zero. Reinsertion touching both shores makes a triangle; touching only the large shore when \(t>a\) makes a \(2a+2\)-cycle; otherwise it extends the large shore. Thus equality in the original graph characterizes \(K_{a,n-a}\).

## Replay

The script tests 15,504 crossing boards at \(k=3\), 6,600 hostile marked-edge transfers, and 11,324 exact harmonic comparisons. The analytic proof has no parameter cutoff.

```js
function pc(x){let n=0;for(;x;x&=x-1)n++;return n;}
function cycle(N,q){
 const adj=N;
 for(let start=0;start<N.length;start++) {
  function dfs(last,A,B,s){
   if(s===q)return !!(adj[last]&adj[start]&~B);
   for(let x=0;x<N.length;x++)if(!(A>>x&1)){
    for(let w=adj[last]&adj[x]&~B;w;w&=w-1)if(dfs(x,A|1<<x,B|(w&-w),s+1))return true;
   }
   return false;
  }
  if(dfs(start,1<<start,0,1))return true;
 }
 return false;
}
const L=Array.from({length:32},(_,x)=>x).filter(x=>pc(x)>=3);
let boards=0;
function choose(at,N){
 if(N.length===5){if(!cycle(N,3))throw Error("C6 missing");boards++;return;}
 for(let j=at;j<L.length;j++)choose(j,[...N,L[j]]);
}
choose(0,[]);
let seed=103;function rand(n){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed%n;}
let hostile=0;
for(let k=3;k<=12;k++)for(let p=6;p<=16;p+=2)for(let j=0;j<110;j++){
 const U=(1<<k)-1,Y=(1<<(2*k-1))-1,N=[U,U];
 for(let i=2;i<p;i++)N.push((Y^U)|(1<<rand(k)));
 function via5(u,v){return N.some((w,z)=>z!==u&&z!==v&&
  (w&N[u])&&(w&N[v])&&pc((w&N[u])|(w&N[v]))>=2);}
 if(via5(0,1)||!Array.from({length:p/2},(_,i)=>i).some(i=>via5(2*i,2*i+1)))throw Error("C5 transfer");
 hostile++;
}
let harmonic=0;
for(let a=2;a<=150;a++)for(let c=0;c<=a;c++){
 let n=2*a+5, f=1n;for(let i=2;i<=n;i++)f*=BigInt(i);
 const ev=j=>f/BigInt(2*j);
 const od=j=>f/BigInt(2*j+1);
 let K=0,pay=0n;
 if(c===0){K=0;for(let l=3;l<=a+2;l++)pay+=f/BigInt(l);}
 else if(c===a)continue;
 else if(c===1){K=2;const J=Math.max(1,Math.floor((a-1)/2));for(let j=1;j<=J;j++)pay+=od(j);}
 else if(c>=a/2){K=Math.ceil(a/2);pay=od(1)+od(2);}
 else{K=c+1;const D=a-2*c,J=D>=5?Math.floor((D+1)/2):2;for(let j=1;j<=J;j++)pay+=od(j);}
 let missing=0n;for(let j=Math.max(2,K+1);j<=a;j++)missing+=ev(j);
 if(pay<=missing)throw Error([a,c,K,pay,missing]);
 harmonic++;
}
return {boards,hostile,harmonic};
```
