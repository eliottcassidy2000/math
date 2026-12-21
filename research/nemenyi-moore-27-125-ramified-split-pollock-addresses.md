# 27 and 125: a ramified planar fold versus a split cubic carrier

Start with [the curvature/duality register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md), which keeps degree, girth, and embedding separate. The new comparison is exact at every prime-power level: **the planar 3-power address splits into two shorter additive clocks, whereas the Gaussian 5-power address stays one cyclic clock.** The Pollock cubic volume can be read exactly in both, but the geometric symmetries available to those clocks differ.

## The 27 rail: degree two, then a noncyclic triangular address

The degree-two Moore graph of diameter 13 is literally the odd cycle $C_{27}$. This is one cyclic distance coordinate, not a triangular lattice. In [the earlier Paley(27) work](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/05-knowledge/results/paley27_moore_seven_pyramidal_pollock_20261209.md), the additive addresses are instead $\mathbb F_3^3$, whose affine lines give named triangles. Yet a third planar address comes from the triangular-lattice ring $E=\mathbb Z[\omega]$, $\omega^2+\omega+1=0$. Put $\pi=1-\omega$. Since $\pi^2=-3\omega$,
\[
 E/\pi^j E\ \cong\
 \mathbb Z/3^{\lfloor j/2\rfloor}\ \oplus\
 \mathbb Z/3^{\lceil j/2\rceil}
 \quad\text{additively}.
\]
For even $j$ this is reduction by a scalar and for odd $j$ it follows by scaling the Smith factors $1,3$ of multiplication by $\pi$. Thus the planar threefold quotient on 27 sites is $\mathbb Z/3\oplus\mathbb Z/9$, neither $C_{27}$'s cyclic address nor the Paley address. The three equal cardinalities have three different additive exponents, 27, 9, and 3.

In the planar quotient one can use the explicit address $(x,y)\mapsto(x\bmod3,x+y\bmod9)$, since $\pi^3=-3-6\omega$ generates the lattice of $x,y\equiv0\bmod3$ with $x+y\equiv0\bmod9$. With triangular nearest-neighbor steps $\pm(1,0),\pm(0,1),\pm(1,1)$ the infinite ball gives $1+3r(r+1)$ sites. The shortest nonzero lost displacement has length six in the triangular graph norm $\max(|x|,|y|,|x-y|)$: the length-three candidates do not have sum zero mod 9, and $(3,6)$ has norm six. Thus the first collision is at radius three; the quotient's shells are $1,6,12,8$, rather than $1,6,12,18$. This triangular quotient is a degree-six address graph, not another degree-two Moore graph.

## The 125 rail: a cyclic Gaussian address, but not a Moore automorphism

The [Fermat orientation construction](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/05-knowledge/results/fermat_orientation_cubic_moore_transition_20261209.md) uses a primitive Gaussian norm and its two complementary cycle rails. At the Fermat prime $5$, $5=(2+i)(2-i)$. The primitive quotient by $(2+i)^j$ stays cyclic of order $5^j$: the kernel of $\mathbb Z\to\mathbb Z[i]/(2+i)^j$ is $5^j\mathbb Z$, since divisible real integers must contain the conjugate factor equally often. Hence the map is onto by the norm count. At $j=3$ the primitive coordinates are $2+11i$, so $125=11^2+2^2$. The two roots of $r^2=-1\bmod125$ are $\pm57$, lifting the complementary directions $\pm2\bmod5$. There is no corresponding Gaussian slope modulo 27, already because $-1$ is not a square mod 3.

In the [two-rail ball computation](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/research/pollock-moore-two-rail-octahedral-balls-and-first-deficit.md), $(a,b)=(11,2)$ gives the cubic graph on 250 vertices diameter 12 and first quotient collision at radius 8, losing exactly $4b+8=16$ sites from the infinite two-rail ball (202 down to 186). At $5$ itself the model gives Petersen, the degree-three diameter-two Moore graph. At 125 it gives a cubic cover, not a new Moore graph and not another Fermat prime.

The factor $125$ also occurs as the [conditional degree-57 Moore eigenlattice gluing channel](https://github.com/eliottcassidy2000/math/blob/79386957ef5601f30ff9fbcfce952df671b67837/research/cauchy-moore-five-adic-global-sum-and-port-checksum.md). Both factors are abstractly cyclic, but the symmetries sharply distinguish them: the Gaussian address admits multiplication by $i$, of order four; the conditional Moore channel is the **coordinate sum modulo 125**, fixed by every vertex permutation. Hence its quarter-turn cannot be imported as a Moore graph relabeling. This is an independent distinction between the depth of a marked arithmetic channel and the geometry of an actual graph.

## An exact Pollock volume split for both cubes

Let $T_n=n(n+1)(n+2)/6$ and $O_n=(2n^3+n)/3$ as in the [archived octahedral/three-axis decomposition](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/research/riemann-pollock-moore-cyclic-simplex-tree-and-octahedral-sectors.md). Every cube has the marked split
\[
 n^3=O_n+2T_{n-1},
 \qquad 27=19+4+4,\quad 125=85+20+20 .
\]
There is a direct partition: in $[0,n-1]^3$ the sites with coordinate sum at most $n-2$ form a simplex of size $T_{n-1}$; their reflections in the cube center have sum at least $2n-1$ and form another copy. The remaining slab has size $O_n$. These are a mixed octahedral/tetrahedral partition, **not** pure Pollock representations. In fact the exact pure minimum counts (unrestricted repeats, positive terms) for $(27,125)$ are $(5,3)$ tetrahedra and $(4,5)$ octahedra. The rankings reverse when the carrier changes.

## Exact finite replay

~~~js
const mod=(n,m)=>(n%m+m)%m;
function shells(sizes,steps,dim){
  let q=[[Array(dim).fill(0),0]], seen=new Set([q[0][0].join(",")]), h=[];
  for(let i=0;i<q.length;i++){
    const [x,r]=q[i];h[r]=(h[r]??0)+1;
    for(const d of steps(x)){
      const y=x.map((a,j)=>mod(a+d[j],sizes[j])), key=y.join(",");
      if(!seen.has(key)){seen.add(key);q.push([y,r+1]);}
    }
  }
  return h;
}
const h=shells([3,9],()=>[[1,1],[-1,-1],[0,1],[0,-1],[1,2],[-1,-2]],2);
const g=shells([125,2],([x,e])=>[[e?57:1,0],[e?-57:-1,0],[0,1]],2);
if(h.join(",")!=="1,6,12,8"||g.length!==13||g.slice(0,9).reduce((a,b)=>a+b)!==186)throw Error("shells");
for(const [n,ts,os] of [[27,5,4],[125,3,5]]){
 for(const [f,expect] of [[i=>i*(i+1)*(i+2)/6,ts],[i=>i*(2*i*i+1)/3,os]]){
  const v=[];for(let i=1;f(i)<=n;i++)v.push(f(i));
  const dp=[0];for(let j=1;j<=n;j++)dp[j]=1+Math.min(...v.filter(x=>x<=j).map(x=>dp[j-x]));
  if(dp[n]!==expect)throw Error("Pollock minimum");
 }
}
~~~

The result links actual carriers and location of the first collision; it does not settle the conjectured general summand bounds or existence of degree-57 Moore graphs.
