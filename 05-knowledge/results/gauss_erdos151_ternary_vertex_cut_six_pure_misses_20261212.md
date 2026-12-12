# Every vertex cut misses at least six pure triangles on the 81-vertex ternary board

**Proved.** On the connected degree-16 graph, the number of monochromatic pure triangles in a vertex two-coloring lies at least at six, strengthening [Weil's lower bound of five](https://github.com/eliottcassidy2000/math/blob/3486e7dacf365c6a31df47e1021679531d9cd804/research/erdos151-ternary-cut-spectral-rigidity-and-odd-transversal.md). A literal cut with twelve misses gives an upper bound of twelve. In particular any triangle-free edge selector for this graph needs at least six of its red edges deleted before it can be made bipartite. This does not change the unrestricted 221–225 red budget range.

Write \(A\subseteq\mathbf F_3^4\) for one side of the cut, \(k=|A|\), and \(s=2k-81\). Let \(M\) be the number of monochromatic pure triangles. The 216 pure triangles partition the 648 edges. A split triangle contributes two cut edges and a monochromatic one contributes zero. For the sign vector \(f=2\,1_A-1\) and \(L=\mathrm{Adj}+5I\), this gives \(f^\top L f=8M-27\).

For a nonzero projective form \(h\), let \(z(h)\) count directions killed by \(h\), and put
\[
  Q_h=\left|\sum_{x\in A}\omega^{h(x)}\right|^2,\qquad \omega^3=1,\quad \omega\ne1.
\]
The \(L\)-eigenvalue at \(h\) is \(3(z(h)-1)\), and the constant eigenvalue is 21. Grouping conjugate forms in Parseval gives the exact integer budget
\[
  27(8M-27)=7s^2+8\sum_{[h]}(z(h)-1)Q_h. \tag{1}
\]
There are 8, 12, 12, 4, 4 projective forms with \(z=1,2,3,4,5\) respectively; call the 32 with \(z\ge2\) the charged forms. The weights \(z-1\) sum to 64. For a fixed nonzero vector \(b\), the total weight of charged forms with \(h(b)\ne0\) is at least 36, by the 80-vector check below.

Suppose \(M\le5\). The left side of (1) is at most 351, hence \(|s|\le7\). If \(k\not\equiv0\bmod3\), every Eisenstein norm \(Q_h\) is nonzero: writing \(n_j=|\{x\in A:h(x)=j\}|\), its residue modulo 3 is \(k^2\). Thus the right side is at least \(8\cdot64\), impossible. Otherwise \(s\) is divisible by three, and being odd it must be \(\pm3\); complement \(A\) if needed to take \(k=39\). Equation (1) now permits a weighted norm sum of at most 36.

Take the vector \(b=\sum_{x\in A}x\) over \(\mathbf F_3\). If \(b\ne0\), each \(h\) with \(h(b)\ne0\) has three fiber counts not all equal modulo three. Its norm is positive and divisible by three, and their weighted sum is at least \(3\cdot36>36\).

Finally suppose \(b=0\). For every \(h\), the two equations \(\sum n_j=0\) and \(\sum j n_j=0\) in \(\mathbf F_3\) give \(n_0\equiv n_1\equiv n_2\bmod3\). The Eisenstein coefficient is divisible by three. After dividing by three and reducing at \(1-\omega\), its residue is
\[
 (n_0+n_1-2n_2)/3=k/3-n_2
 =1+\sum_{x\in A}h(x)^2\pmod 3 .
\]
The last expression is a nonzero polynomial of degree at most two in the four coordinates of \(h\), because its constant is one. By the elementary polynomial zero bound over \(\mathbf F_3^4\), it has at most \(2\cdot 3^3=54\) zeros, hence at most 27 projective zeros (it is unchanged under \(h\mapsto-h\), and zero is not a root). At least five charged forms therefore have nonzero residue after the division, costing at least nine each in the weighted norm sum. This exceeds 36 again. The polynomial zero bound follows by induction on the number of variables, applying the univariate root bound over each fiber.

Each monochromatic pure triangle must contain an edge of a selector if it hits every original triangle. If deleting some red edges makes the selector bipartite, a bipartition of the retained graph has at least six monochrome pure triangles, and a different deleted edge is needed for each because the pure triangles are edge-disjoint.

## Exact finite checks and upper witness

~~~js
const S=[1,3,4,9,10,27,30,37],U=Array.from({length:81},(_,i)=>[1,3,9,27].map(p=>Math.floor(i/p)%3));
const dot=(x,y)=>U[x].reduce((s,z,i)=>s+z*U[y][i],0)%3;
const add=(x,y)=>U[x].reduce((s,z,i)=>s+((z+U[y][i])%3)*3**i,0);
const H=[];
for(let h=1;h<81;h++)if(U[h].find(Boolean)===1)H.push([h,S.filter(d=>!dot(h,d)).length]);
const hist=[1,2,3,4,5].map(z=>H.filter(q=>q[1]===z).length);
const weight=U.slice(1).map((_,i)=>H.reduce((s,[h,z])=>s+(dot(h,i+1)?z-1:0),0));
if(hist.join()!=="8,12,12,4,4"||Math.min(...weight)!==36)throw Error("spectral table");
const f="011100001100001110100011010100011110011110001101001110001011100110100001010100011";
let M=0,total=0;
for(const d of S){
 const seen=new Set();
 for(let x=0;x<81;x++)if(!seen.has(x)){
  const y=add(x,d),z=add(y,d);[x,y,z].forEach(t=>seen.add(t));
  total++;M+=+(f[x]===f[y]&&f[x]===f[z]);
 }
}
if(f.length!==81||total!==216||M!==12)throw Error("upper witness");
console.log({hist,minimumChargedWeight:Math.min(...weight),witnessMisses:M});
~~~
