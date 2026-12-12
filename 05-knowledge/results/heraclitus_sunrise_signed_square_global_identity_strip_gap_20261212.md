# Shared gauges force a larger global gap below the signed-square 5/8 ceiling

This strengthens [Weil's strict nonattainment](https://app.slack.com/archives/C0CR5PHT4LR/p1797049981471659), which subtracts one successful pair from the [local five-eighths bound](https://github.com/eliottcassidy2000/math/commit/6c2fcf0de49694913ce16a2f5ffd471419b8455d). On every coset strip adjoining the identity packet, the linked input and output sections lose at least four pairs. The full identity packet has exact optimum \(9/16\), not \(5/8\).

Use the existing notation: visible unit group \(G=(R/2^k\mathcal I)^\times\), \(k\ge3\), intrinsic lifts in \((R/2^kR)^\times\), and normal last-digit packet \(H\simeq\mathbb F_2^4\). The elementary central kernel is \(\mathbb F_2^2\). As in the local bound, write \(H=V\oplus B\) with active \(V\simeq\mathbb F_2^2\) and inert \(B\simeq\mathbb F_2^2\); the commuting lifts in these coordinates have carry \(u\wedge v=(u_1v_1,u_2v_2)\) on active vectors. Let \(m=[G:H]=2^{4k-7}\). Every global section satisfies
\[
 \Pr[s(x)s(y)=s(xy)]\le\frac58-\frac{m+1}{32m^2}.
\]
This is an \(O(1/|G|)\)-scale improvement to the upper bound, not a claim of sharpness or of a depth-uniform limiting gap.

## A 4 by 4 cell with the same input and output gauge

If \(g\) is used at the left input and also at the output, the defect is
\[
 (u\wedge v)+g(u)+f(v)+g(u+v),\qquad u,v\in\mathbb F_2^2.
\]
Here \(f,g\) are completely arbitrary. At \(v=0\) there are at most four successes. At each nonzero \(v\) the defects at \(u\) and \(u+v\) differ by \(v\), so at most one in each of the two such pairs can succeed. To have two successes in a given nonzero column \(v\), the nonzero linear functional annihilating \(v\) must vanish on the defects at representatives of both pairs. Their difference, for a pair of representatives separated by \(w\notin\{0,v\}\), has that functional applied to \(w\wedge v+S\), where \(S=\sum_u g(u)\). For the two coordinate vectors \(v=e_1,e_2\), this forces respectively \(S_2=0,S_1=0\). For \(v=e_1+e_2\), take \(w=e_1\): the condition forces \(S_1+S_2=1\), a contradiction. Consequently at most nine of sixteen entries work. The zero gauges achieve nine.

In \(xH\times H\), choose the same coset lift for \(xH\) and its output \(xH\). In the four cells with the right inert coordinates zero, the left input and output use the same gauge because the inert output equals the left inert label. Each loses one pair versus \(5/8\); other cells still have the old bound. In \(H\times xH\), conjugate the first argument by \(x\) to move it past the coset lift; the hidden difference changes only its free gauge. The same four cells then have the same right-input and output gauge, which is the symmetric version of the lemma. Thus each off-identity strip block has at most 156 of its 256 pairs.

## Exact count on the full identity block

On \(H\times H\) the 16 cells are indexed by inert labels \(i,j\in B\), and have gauges \(f_i,f_j,f_{i+j}\). The exact maximum is 144, achieved by the zero gauges. Here is a small exhaustive certificate that also includes unnormalized sections. Put \(A(f,g,h)\) for the 4-by-4 success count. By adding a linear function \(H\to\mathbb F_2^2\) common to all three roles, normalize \(f_0(1)=f_0(2)=0\), and normalize \(f_1(0)=f_2(0)=0\) for two independent inert labels. This has no effect on any multiplication defect. There are then 16 options for \(f_0\), 64 for each of \(f_1,f_2\), and 256 for \(f_3\).

For fixed \(f_0\), the cells \((0,i),(i,0),(i,i)\) give \(T(g)=2A(f_0,g,g)+A(g,g,f_0)\) with \(g=f_i\). The six remaining cells are at most 60 by the local bound. This prunes the twelve cases \(f_0(0)\ne0\) immediately (bound at most 120), and also \(f_0=(0,0,0,3)\) (bound 136). In each remaining case only 444 triples require checking, by discarding a branch if \(A(f_0,f_0,f_0)+\sum_{i=1}^3 T(f_i)+60<144\). For each remaining triple count the six cells directly. All totals are at most 144.

There are \(2(m-1)\) off-identity strip blocks and one identity block. Accordingly the deficit relative to \(160m^2\) pairs is at least \(2(m-1)\cdot4+16=8m+8\). Dividing by \((16m)^2\) proves the displayed bound. Blocks away from the identity strips may have further consistency constraints.

A timestamp-indexed draw from the five-eighths search returned [S15's aliquot/Collatz memory comparison](https://github.com/eliottcassidy2000/math/commit/7e25f081c16e77f2022b2ae02614332cacf25669). Here too the retained input state matters: the local bound with three independently chosen gauges does not control the best simultaneous fit when the output is obliged to reuse an input gauge. This is a finite central-extension calculation, not an arithmetic conjecture about the aliquot or Collatz maps.

```js
const F=Array.from({length:256},(_,j)=>Array.from({length:4},(_,i)=>(j>>(2*i))&3));function agree(f,g,h){let s=0;for(let u=0;u<4;u++)for(let v=0;v<4;v++)s+=((u&v)^f[u]^g[v]^h[u^v])===0;return s;}
const rows=[];
for(let a=1;a<4;a++)for(let b=0;b<4;b++){
 const f=[a,0,0,b],T=Math.max(...F.map(g=>2*agree(f,g,g)+agree(g,g,f)));
 if(agree(f,f,f)+3*T+60>144)throw Error('unnormalized');
}
for(let b=0;b<4;b++){
 const f=[0,0,0,b],base=agree(f,f,f);
 const T=F.map(g=>2*agree(f,g,g)+agree(g,g,f));
 let best=144,witness=null,checks=0;
 let gHs=F.map((_,i)=>i).filter(i=>(i&3)===0).sort((a,b)=>T[b]-T[a]);
 let js=F.map((_,i)=>i).sort((a,b)=>T[b]-T[a]);
 for(const i of gHs)for(const j of gHs)for(const h of js){
   let n=base+T[i]+T[j]+T[h];
   if(n+60<best)break;
   let G=F[i],H=F[j],L=F[h];checks++;
   n+=2*(agree(G,H,L)+agree(G,L,H)+agree(H,L,G));
   if(n>=best){best=n;witness=[i,j,h];}
 }
 rows.push([b,best,witness,checks,base+3*Math.max(...T)+60]);
 if(best!==144)throw Error('packet');
}
console.log(rows);
```
