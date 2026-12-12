# A local degree-to-book dictionary for Erdős #1033 and #600

[Erdős #1033](https://www.erdosproblems.com/1033) asks for a triangle with large **ambient degree sum** when e>n²/4. [Erdős #600](https://www.erdosproblems.com/600) asks how the edge threshold changes when every edge must lie in at least one triangle and one forces a larger **book** (triangles sharing one edge). The two thresholds test different regimes.

## The exact shared statistic

For a triangle T=xyz let D(T)=d(x)+d(y)+d(z), U(T)=N(x)∪N(y)∪N(z), and K(T)=N(x)∩N(y)∩N(z). For an edge e=uv let c(e)=|N(u)∩N(v)|. Then inclusion-exclusion gives

    D(T)=|U(T)|+c(xy)+c(yz)+c(zx)−|K(T)|.

So the book size b of the whole graph satisfies b≥ceil((D(T)−n)/3). The triangle-specific inequality retaining the correction |K(T)| and union size is stronger. For a cap b, the exact slack is

    n+3b−D(T)=(n−|U(T)|)+Σ_(e⊂T)(b−c(e))+|K(T)|.

The three terms separately count uncovered vertices, unused book capacity on the marked edges, and common neighbors of all three. This gives a structural local diagnostic rather than a threshold analogy. In particular for #600's forbidden-book family with 1≤c(e)≤r−1, every triangle has degree sum at most n+3(r−1).

## Exact overlap accounting

Summing over triangles, with t(v) the number incident to v and k4 the number of copies of K4, gives

    Σ_v d(v)t(v) = Σ_T |U(T)| + Σ_e c(e)^2 − 4 k4.

The quadratic term is literal: e belongs to c(e) triangles, so its codegree contributes c(e)^2 when summed over all marked triangles. Each K4 contributes once at each of its four marked triangles to |K(T)|. Since c(e)^2=c(e)+2 binom(c(e),2), the extra degree mass tests pairs of triangle pages sharing an edge, with the K4 correction explicit. For r=2 all edges are in exactly one triangle, hence both the overlapping-page count and the K4 term vanish.

## Why the local constant is sharp and why neither conjecture follows

Start with xyz. Attach b−1 private pages to each of its three edges; each page is adjacent only to the endpoints of that edge. Attach any number k of disjoint private pairs to x, linking each pair internally and linking both its vertices to x. Every edge is in a triangle, the largest book has b pages, and at xyz all three terms in the slack vanish. On n=3b+2k vertices it attains D(T)=n+3b. Thus no stronger uniform conversion follows from the edge-coverage condition alone.

The [posted Astra #1033 argument](https://github.com/1337isnot1337/solved-conjectures/tree/main/results/erdos-1033-triangle-degree-sums) claims an asymptotic coefficient about 1.463877, which would give about 0.1546n pages via the basic conversion, less than the classical n/6 dense-book guarantee (see [Conlon, Fox and Sudakov](https://www.its.caltech.edu/~dconlon/books-vs-triangles.pdf)). It is therefore not a new dense lower bound. More importantly #600 fixes r in a triangle-covered **sparse** regime; one cannot invoke the >n²/4 hypothesis there. The local/aggregate dictionary does not prove either the diverging threshold gap or the ratio-one claim in #600, and does not independently validate the posted #1033 proof.

## Bounded replay

Exact integer checks on all 1,099 labelled graphs on one through five vertices, and 36 members of the sharp triangle-covered family. The proof is the counting argument, not the range of replay.

```js
const ck=x=>{if(!x)throw Error('certificate');};
function check(A){
 const n=A.length,V=Array.from({length:n},(_,i)=>i);
 const D=A.map(r=>r.reduce((a,b)=>a+b,0));
 const c=(i,j)=>V.filter(v=>A[i][v]&&A[j][v]).length;
 let L=0,R=0,B=0,anchor=0,all=true;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j]){
  const z=c(i,j);B=Math.max(B,z);all&&=z>0;R+=z*z;
  for(let k=j+1;k<n;k++)if(A[i][k]&&A[j][k]){
   const U=V.filter(v=>A[i][v]||A[j][v]||A[k][v]).length;
   const t=V.filter(v=>A[i][v]&&A[j][v]&&A[k][v]).length;
   const d=D[i]+D[j]+D[k];L+=d;R+=U-t;
   ck(d===U+c(i,j)+c(j,k)+c(k,i)-t);
   if(i===0&&j===1&&k===2)anchor=d;
  }
 }
 ck(L===R);return {B,anchor,all};
}
function blank(n){return Array.from({length:n},()=>Array(n).fill(0));}
function add(A,i,j){A[i][j]=A[j][i]=1;}
let graphs=0;
for(let n=1;n<=5;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 for(let m=0;m<2**E.length;m++){
  const A=blank(n);E.forEach(([i,j],k)=>{if(m>>k&1)add(A,i,j)});check(A);graphs++;
 }
}
for(let b=1;b<=6;b++)for(let k=0;k<=5;k++){
 const n=3*b+2*k,A=blank(n),E=[[0,1],[1,2],[0,2]];
 E.forEach(([i,j])=>add(A,i,j));
 let v=3;for(const [i,j] of E)for(let s=1;s<b;s++,v++){add(A,i,v);add(A,j,v);}
 for(let s=0;s<k;s++,v+=2){add(A,0,v);add(A,0,v+1);add(A,v,v+1);}
 const x=check(A);ck(x.all&&x.B===b&&x.anchor===n+3*b);
}
ck(graphs===1099);
```
