# Weighted Gaussian-routing reads at distances two and three modulo four

In one Gaussian prime layer, holders of $\pi$ and of its conjugate give a complete bipartite routing board with $r$ rows and $s$ columns. Their Gaussian valuations are the routing margins, as in the [prime-flow triangle](https://github.com/eliottcassidy2000/math/commit/cd939fe10a340d673e04abec6647ac764a5ed6f4). At four or more vertices different nonnegative routings can have identical margins. An edge read may be repeated, so put a nonnegative integer weight on each edge, and measure distance by the number of individual read positions on which two routings disagree.

Let $B_{r,s}(d)$ be the least total number of reads giving distance at least $d$ uniformly over distinct routings with common margins (the margins are allowed to vary). For $r,s\ge2$ we have
\[
 B_{r,s}(1)=rs-r-s+1,\qquad B_{r,s}(2)=rs-r-s+2,
\]
and, for all integers $k\ge0$,
\[
 B_{r,s}(4k+3)=(k+1)rs-1.
\]
For comparison $B_{r,s}(4k)=krs$ for $k\ge1$ by rectangle averaging. The $4k+3$ result uses integer reads; weighting all edges by the fractional value $(4k+3)/4$ would give a different budget. This prices recovery of a **routing** from known marginals; it does not claim every margin board is produced by a positive rational Sunrise section.

## From reads to weighted girth

A difference of routings with common margins is a circulation, so its nonzero support contains a simple even cycle. Conversely any simple even cycle gives an alternating unit swap between two nonnegative routings with those margins. Thus the minimum distance over common margins is exactly the minimum total weight of a simple cycle. This is the alternating-cycle move for [contingency tables](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Diaconis/Diaconis8.pdf#page=16), applied to read multiplicities rather than to connectivity of a sample space.

## Distances one and two

For distance one the zero-weight edges must form a forest, and a spanning zero tree is possible. For distance two, if the zero forest has at most $r+s-2$ edges, the nonzero edges already cost at least $rs-r-s+2$. Otherwise it is a spanning tree. Any chord of that tree closes a cycle with vanishing weights elsewhere and so costs at least two, giving the same bound. For attainment let the zero edges consist of two disjoint stars, one centered on each side, together spanning all vertices. All other edges have weight one. A cycle with only one read would give an unmarked path between the endpoints of that read, so the endpoints would be in one star. Each star is already an induced bipartite subgraph; there is no such additional edge. Thus the minimum cycle weight is at least two.

## Distances of the form $4k+3$

Let $m=k+1$. In any two rows the column sums $c_1,\dots,c_s$ of their read weights satisfy $c_i+c_j\ge4m-1$ for distinct columns. Hence their total is at least $2ms-1$. To see this, if all $c_i\ge2m$ the claim is immediate. Otherwise let the minimum be $2m-a$, $a\ge1$; each other $c_j$ is at least $2m+a-1$, and the sum is at least $2ms-1+(s-2)(a-1)$.

Now each pair of row sums is at least $2ms-1$. If all row sums are at least $ms$ we are done. Otherwise let the smallest be $ms-b$, $b\ge1$; each other row is at least $ms+b-1$. This gives total at least $mrs-1+(r-2)(b-1)$. The lower bound follows using rectangles alone. For attainment put weight $m$ everywhere except one edge of weight $m-1$. Each length-$\ell$ cycle has weight at least $m\ell-1\ge4m-1$.

## Which arrays attain the odd budget?

For $r,s\ge3$ there is one low row and one low column, each low by one relative to the constant-$m$ array. Every other row and column has its constant-array sum. When at least one side has size at least four, all minimizers, up to permutations, have one of two deviation patterns:
1. A single $-1$ at the intersection of the low row and low column.
2. In a $2\times2$ subboard containing that intersection, deviations $\left[\begin{smallmatrix}0&-1\\-1&1\end{smallmatrix}\right]$ with the zero at the low-row/low-column intersection, and zero elsewhere.

For a proof, transpose if necessary so $r\ge4$. Let $a_j$ be the low row's deviation in column $j$. Every pair of that row with a normal row attains the two-row bound proved above. Since $s\ge3$, its pair column sums are exactly one $2m-1$ and $s-1$ copies of $2m$. If $n_j$ normal rows put the deficit in column $j$, the column sum then gives $(r-2)a_j+n_j=1$ at the low column and zero elsewhere. The nonnegative $n_j$ sum to $r-1$. At the low column the only possible $n_j$ values are $1,r-1$ modulo $r-2$ in the allowed range. They yield the two arrays above. Both satisfy the full cycle conditions: a rectangle containing both negatives in the second pattern also contains the positive, and longer cycles lose at most two from their constant-$m$ weight.

For $3\times3$ the same equations permit one extra pattern, up to permutations:
\[
 \begin{pmatrix}
 1&-1&-1\\[-2pt]
 -1&0&1\\[-2pt]
 -1&1&0
 \end{pmatrix}.
\]
Indeed the new case has $n_j=0$ at the low column, so $a_j=1$ there. If the other counts are $(2,0)$ one rectangle loses two; $(1,1)$ gives the displayed array. Its rectangles pass, but a six-cycle can lose four, so it is allowed precisely for $m\ge2$. This is a case where testing rectangles suffices for the budget but not for classifying all optimal arrays.

## Exact replay

The following enumerates read arrays up to the candidate budget for six small boards, checks all their simple cycles, and counts minimizers.

~~~js
const output=[];
for(const [r,s,d] of [[2,2,2],[2,3,3],[3,3,2],[3,3,3],[3,3,7],[3,4,3]]){
 const cycles=[];
 for(let i=0;i<r;i++)for(let j=i+1;j<r;j++)for(let a=0;a<s;a++)for(let b=a+1;b<s;b++)
  cycles.push([i*s+a,i*s+b,j*s+a,j*s+b]);
 if(r===3)for(let a=0;a<s;a++)for(let b=0;b<s;b++)for(let c=0;c<s;c++)
  if(a!==b&&b!==c&&a!==c)cycles.push([a,b,s+b,s+c,2*s+c,2*s+a]);
 const cap=d===2?r*s-r-s+2:(d+1)/4*r*s-1;
 const W=[],ending=Array.from({length:r*s},()=>[]);
 for(const cyc of cycles)ending[Math.max(...cyc)].push(cyc);
 let best=Infinity,count=0;
 function run(i,used){
  if(i===r*s){
   if(used<best){best=used;count=0;}
   if(used===best)count++;
   return;
  }
  for(let x=0;x<=Math.min(d,cap-used);x++){
   W[i]=x;if(ending[i].every(c=>c.reduce((sum,j)=>sum+W[j],0)>=d))run(i+1,used+x);
  }
 }
 run(0,0);if(best!==cap)throw Error("budget");
 output.push({r,s,d,best,count});
}
return output;
~~~
