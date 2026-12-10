# A determinant filter and the 24,624 coordinate-line trees of the ternary cube

The [minimum-switch voltage census](https://github.com/eliottcassidy2000/math/commit/fe9e3ec3e0176e07c1aa73c348c55bc0a65aeb01) identifies forward Hamilton cycles with spanning incidence trees of labeled lines; [Gauss's plane formula](https://github.com/eliottcassidy2000/math/commit/aed7a3f9aab4e35595aceb10e59cfc7f907ab930) and [Euler's parallel-class recursion](https://app.slack.com/archives/C0CR5PHT4LR/p1796928275629159) count identifiable sectors. Here is an exact determinant expression for all sectors, and a census when the quotient is \(\mathbb F_3^3\) and only the three coordinate directions are available. There are **24,624** trees, of which **23,166** have no full parallel class.

## Matrix-tree filter for all available lines

For each geometric \(p\)-point line \(L\), let \(w_L\) be its number of allowed switch labels. Choose any root vertex of \(L\) and put the \(p-1\) ordinary edges of a star there, tagging them by \(L\). Give them weight \(z_L\), except one designated edge of each star, which gets weight \(w_L z_L\). Form the usual weighted Laplacian and delete one common row and column. Average its determinant over \(z_L\) independently ranging over the \((p-1)\)-st roots of unity. For \(p=2\) the average has just one term.

By the matrix-tree theorem, the degree of an ordinary spanning tree in \(z_L\) is the number of edges it uses from that star, between 0 and \(p-1\). The average keeps exactly degree 0 or \(p-1\) on every star. A retained ordinary tree therefore uses entire stars and has weight \(\prod_L w_L\) over those stars. Replacing each entire star by its original line's incidence vertex gives the same connectivity, and the number of edges minus the number of vertices stays unchanged under the replacement. Thus it is a tree if and only if the original incidence graph is a tree. This proves the filter for arbitrary missing directions and lift multiplicities. One phase can be fixed equal to 1 because total degree is always \(|G|-1\), divisible by \(p-1\). Over the ternary field the filter uses only signs and integer Laplacians.

## Cubic coordinate census

An incidence tree here uses 13 lines on 27 points. The exact direction profiles below are sorted and totals include all permutations of the directions:

| Number of lines in the three directions | Trees |
|---|---:|
| \(1,3,9\) | 1,458 |
| \(1,5,7\) | 4,374 |
| \(3,3,7\) | 4,374 |
| \(3,4,6\) | 4,536 |
| \(3,5,5\) | 7,290 |
| \(4,4,5\) | 2,592 |
| **Total** | **24,624** |

For example if coordinate direction labels have multiplicities \(w_1,w_2,w_3\) per line, each sorted profile contributes its count divided by the number of distinct permutations, times the sum of the corresponding distinct monomials in the \(w_i\). The full-class count also follows without a search: there are three choices of direction to contract, six coordinate trees on the quotient plane, and \(3^4\) coordinate-direction lifts of their four lines. The full parallel class determines all its lines, so this gives \(3\cdot6\cdot3^4=1458\). Only 3, not 9, lifts per line are available when the directions are restricted to coordinate axes.

The following exact replay enumerates every subset of lines not ruled out by an incidence cycle. Adding a line is legal exactly when its \(p\) points meet \(p\) different current components. Reaching 13 lines then leaves one component, so the test admits exactly the required trees. The small checks include the six coordinate-plane trees and the 384 ordinary spanning trees of the binary cube.

~~~js
function census(p,d) {
 const N=p**d, m=(N-1)/(p-1), L=[];
 for(let k=0;k<d;k++) {
   const a=p**k;
   for(let x=0;x<N;x++)if(Math.floor(x/a)%p===0)
     L.push({k,x:Array.from({length:p},(_,i)=>x+i*a)});
 }
 const parent=Int32Array.from({length:N},(_,i)=>i), size=new Int32Array(N).fill(1);
 const log=[], degree=new Int32Array(d), hist=new Map(); let total=0;
 function f(x){while(x!==parent[x])x=parent[x];return x;}
 function union(x,y){if(size[x]<size[y])[x,y]=[y,x];parent[y]=x;size[x]+=size[y];log.push([x,y]);return x;}
 function dfs(i,s){
   if(s===m){total++;const k=Array.from(degree).sort((a,b)=>a-b).join(",");hist.set(k,(hist.get(k)||0)+1);return;}
   if(L.length-i<m-s)return;
   const l=L[i], roots=l.x.map(f);
   if(new Set(roots).size===p){
     const t=log.length;let x=roots[0];
     for(let j=1;j<p;j++)x=union(x,roots[j]);
     degree[l.k]++;dfs(i+1,s+1);degree[l.k]--;
     while(log.length>t){const[x,y]=log.pop();parent[y]=y;size[x]-=size[y];}
   }
   dfs(i+1,s);
 }
 dfs(0,0);return {p,d,total,hist:Array.from(hist).sort((a,b)=>a[0].localeCompare(b[0]))};
}
const a=census(2,3), b=census(3,2), c=census(3,3);
if(a.total!==384 || b.total!==6 || c.total!==24624)
  throw Error(JSON.stringify([a,b,c]));
const expected=[["1,3,9",1458],["1,5,7",4374],["3,3,7",4374],
                ["3,4,6",4536],["3,5,5",7290],["4,4,5",2592]];
if(JSON.stringify(c.hist)!==JSON.stringify(expected))throw Error(JSON.stringify(c));
~~~

This is a directed minimum-switch lift census, not a statement about all undirected Hamilton cycles or the full Lovász problem.
