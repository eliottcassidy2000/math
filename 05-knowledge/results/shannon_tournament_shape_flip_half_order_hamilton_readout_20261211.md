# Half-order graph flips suffice to read the Hamilton-active supports

December 11, 2026. Continue [Riemann's matching-flip dictionary](https://github.com/eliottcassidy2000/math/commit/840b21301952ed72a74556772c810f88d55b4380) and [Euclid's shorter-packet obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796957488317779). From path-shaped and cycle-shaped coordinated flips of at most \(\lceil n/2\rceil\) edges, and one three-star probe, one can decode the **support and magnitude of the Hamilton-path Walsh coefficients** for \(n\ge5\). The maximum probe size is sharp on the unlabeled quotient for \(n\equiv0,3\pmod4\), \(n\ge7\), even if all smaller shapes are available. This is an eigenvalue readout, not a claim that the operators alone evaluate a tournament's Hamilton count.

## Shape counts from eigenvalues

Sum the flip operator over all copies of a fixed simple edge shape \(F\) in \(K_n\). On the Walsh character with support \(S\), its eigenvalue is the sum of \((-1)^{|F'\cap S|}\) over those copies \(F'\). Expand the product of \(1-2\,1_{\{e\in S\}}\). The highest term is \((-2)^{|E(F)|}\) times the number of copies of \(F\) in \(S\). The other terms use smaller subgraph counts, with coefficients depending only on completions of the subshape in \(K_n\). We count noninduced copies.

Use the one-edge, two-edge path and three-star probes to test whether the support contains a three-star: the only nonempty proper subshapes of the star are edges and wedges. A support with a three-star cannot contribute to Hamilton paths. On a support of maximum degree two, connected path and cycle subgraph counts through \(j\) edges determine all subgraph counts through \(j\) edges. To see this, group homomorphisms from a connected test by their image: a point, path or cycle, with at most the original number of edges. For any fixed image the number of onto homomorphisms depends only on its type. For disconnected tests multiply the homomorphism counts of the components, then invert the sum over vertex-kernel partitions to get the injective counts. Quotients with loops have zero homomorphisms. Passing to injective counts gives every subgraph count. Consequently the path and cycle probes in increasing edge size recover their own shape counts without any disconnected probes.

## Half-order reconstruction

Put \(b=\lceil n/2\rceil\). Query path counts \(P_j\) through \(j=b\) edges, with \(P_0=n\), and cycle counts of lengths up to \(b\). Remove the contributions of these known cycles from the path counts to form \(Q_j\). Each longer cycle contributes a constant to every \(Q_j\), whereas an \(\ell\)-edge path component contributes \((\ell-j+1)_+\). Therefore
\[
 Q_j-2Q_{j+1}+Q_{j+2}=\#\{\text{path components of }j\text{ edges}\},
 \qquad 0\le j\le b-2.
\]
This identifies isolated vertices too. Every unaccounted component has at least \(b\) vertices. If only one remains, the remaining vertex and edge totals distinguish a path from a cycle and give its order. The only possibility for two is \(n=2b\) with two paths each on \(b\) vertices, since cycles on \(b\) vertices were already removed. Its edge total is two below its vertex total, distinct from either single-component case. This recovers the entire maximum-degree-two support up to isomorphism.

In the Hamilton path count, expand the indicator of each spanning order in the arc signs. Only a path forest can lie in an ordering's adjacency set. Every odd-edge path component forces cancellation by reversing that path. For a support \(S\) consisting of disjoint even-edge paths, the number of contracted block orders is \((n-|E(S)|)!\) and its \(c\) nontrivial paths each have two orientations contributing the same sign. The absolute coefficient is therefore
\[
 2^{-(n-1)} 2^c(n-|E(S)|)! .
\]
Thus the readout detects every nonzero direction and gives its magnitude; its sign still refers to a chosen orientation convention. The required menu is only \(b\) paths, \(b-2\) cycles and one star.

## Sharp lower family

Euclid's pair \(P_{2r-1}\) and \(C_r\sqcup P_{r-1}\) (subscripts count vertices) has equal subgraph counts below \(r\) edges. Their connected path counts agree and neither has a short cycle, so the homomorphism argument above proves equality for all smaller probes, including disconnected ones. Adding one isolated vertex to both preserves that equality. At size \(r\) the cycle probe splits them by absolute gap \(2^r\); the \(r\)-edge path probe instead splits them by \(2^r(r-1)\), since only the first support contains those long paths.

For even \(r\ge4\), both signed orbit averages on the unlabeled quotient survive: rotations, path reflection, and cycle reflection preserve the product of coherently referenced edge signs, as each reflected support component has even edge count. But only the path support is Hamilton-active. For \(n=2r-1\) or \(2r\) this is the matching lower bound to \(\lceil n/2\rceil\). The following small replay verifies the two eigenvalue gaps at \(r=4,6\).

~~~javascript

function board(r,type){
 const n=2*r-1,a=Array.from({length:n},()=>Array(n).fill(0));
 function e(i,j){a[i][j]=a[j][i]=1;}
 if(!type){for(let i=0;i<n-1;i++)e(i,i+1);}
 else{for(let i=0;i<r;i++)e(i,(i+1)%r);for(let i=r;i<n-1;i++)e(i,i+1);}
 return a;
}
function pathCycleValues(a,max){
 const n=a.length,path=Array(max+1).fill(0),cyc=Array(max+1).fill(0);
 function rec(ini,tail,used,j,sign){
  path[j]+=sign;
  if(j>=2)cyc[j+1]+=sign*(a[tail][ini]?-1:1);
  if(j===max)return;
  for(let y=0;y<n;y++)if(!(used>>y&1))rec(ini,y,used|(1<<y),j+1,sign*(a[tail][y]?-1:1));
 }
 for(let i=0;i<n;i++)rec(i,i,1<<i,0,1);
 return [path.slice(1).map(x=>x/2),cyc.slice(3,max+1).map((x,i)=>x/(2*(i+3)))];
}
for(let r of [4,6]){
 const [A,X]=pathCycleValues(board(r,0),r),[B,Y]=pathCycleValues(board(r,1),r);
 if(A.some((x,i)=>x-B[i]!==(i===r-1?(-2)**r*(r-1):0)))throw Error(r);
 if(X.some((x,i)=>x-Y[i]!==(i===r-3?-((-2)**r):0)))throw Error(r);
 console.log([r,A,B,X,Y]);
}
~~~
