# Conductor repair as a weighted tournament score, and a compressed rainbow-tree readout

Starting from [the mixed-sign rooted-forest criterion](habiro_conductor_arbitrary_mixed_allocation_rooted_forest_20261210.md), there is an exact solution when site costs differ by inertia axis. The savings from odd signs are controlled by the **cost of the second odd axis, delayed to the third position if needed**. At the minimum site count the smallest tight prefix is literally the source strong component of a score-realizing tournament. The sparse constructions can also be counted by a compressed determinant. These are finite coefficient-detection results, not a computation of the actual Habiro square.

## 1. Inhomogeneous site cost and an exact greedy vector

Fix \(r\ge3\) axes and let \(O\) specify the odd-negative-parity bundles. Full detection is possible exactly when the size vector \(m_i\) satisfies \(m(S)=\sum_{i\in S}m_i\ge g_O(S)\) for every subset, where
\[
 g_O(S)=
 \begin{cases}
 |S|,&|S|\le2,\\[2pt]
 \binom{|S|}{2}+\mathbf1_{|S\cap O|\le1},&|S|\ge3 .
 \end{cases}
\]
This is the clique formula with the positive per-axis requirement; two-site cliques are automatically covered by positivity.

Suppose one site in axis \(i\) costs \(c_i>0\), independent of its sign. Order axes so \(c_1\ge\cdots\ge c_r\), and let \(S_j=\{1,\ldots,j\}\). Then the vector
\[
                         m_j=g_O(S_j)-g_O(S_{j-1})
\]
is feasible and minimizes \(\sum c_j m_j\). It is the unique size minimizer if all costs are distinct. Indeed \(g_O\) has increasing marginal increments: adding an element to a set of size \(k\ge3\) contributes either \(k-1\) or \(k\), and for the next larger size the smallest possible increment is \(k\); at \(k=0,1\) it contributes 1 and at \(k=2\) contributes 1 or 2. For a subset \(S\), compare each of its successive marginal increments with the larger prefix used in \(m_j\); summing gives \(m(S)\ge g_O(S)\). Finally \(\sum c_j m_j=\sum_j(c_j-c_{j+1})m(S_j)\) with \(c_{r+1}=0\), so attaining all prefix lower bounds is optimal, and strict cost gaps force those equalities.

With no odd pair the sequence is \((1,1,2,3,4,\ldots,r-1)\). If there are at least two odd bundles, let \(t\) be the position of the second of them in cost order. Relative to this unsigned sequence the greedy vector drops **one** site, in position \(\max(3,t)\). Thus the exact weighted saving is \(c_{\max(3,t)}\). If declaring a bundle odd costs an additional \(\kappa_i\ge0\), one may optimize over 0 or 2 odd bundles only, because later odd marks do not improve the size saving. The net gain is
\[
             \max\!\left(0,\ \max_{1\le i<j\le r}
                              (c_{\max(3,j)}-\kappa_i-\kappa_j)\right).
\]
This is a linear scan in the sorted order, maintaining the least earlier \(\kappa_i\). The conclusion treats symbolic additive per-site costs and per-bundle mark penalties, not the actual sizes of the primes constructed by CRT.

## 2. The source-SCC dictionary at minimum total size

Let \(N=\sum m_i=\binom r2\). The unsigned inequalities \(m(S)\ge\binom{|S|}{2}\) are precisely the capacity test for orienting every edge of a complete graph toward an endpoint with indegree \(m_i\). One proof is bipartite matching: put the edges on one side and \(m_i\) copies of vertex \(i\) on the other, with the two endpoint bundles as its options. Hall reduces to the clique inequalities because a set of edges supported on \(S\) has size at most \(\binom{|S|}{2}\). All slots must be used at equality.

In **every** realizing tournament the difference \(m(S)-\binom{|S|}{2}\) counts exactly the arcs entering \(S\) from outside. Thus all tight nonempty sets are initial unions of strong components (the component quotient of a tournament is a transitive tournament). The smallest is the unique source strong component. It has size at least three since every \(m_i>0\). Full detection at this minimal total therefore holds exactly when **that source component contains at least two odd bundles**. This recovers the three first marks for \((1,1,1,3)\) without inspecting any conductor primes. More generally the cheapest freely marked allocation is the indegree vector of a source triangle joined to a transitively ordered tail, with the high-cost axes occupying that triangle.

## 3. Count the sparse arithmetic witnesses with a small matrix

Use the rooted multigraph of [the available sparse columns](habiro_conductor_arbitrary_mixed_allocation_rooted_forest_20261210.md): even color \(ij\) offers every edge between its two bundles, and odd color \(ij\) offers one root edge per site of those bundles. Parallel root edges retain their colors. Weight each available edge of color \(ij\) by a formal \(z_{ij}\); optionally add a new root edge of weight \(t\) at every site. Let
\[
 d_i=t+\sum_{j:ij\ {\rm even}}m_jz_{ij}+\sum_{j:ij\ {\rm odd}}z_{ij}.
\]
The root-deleted Laplacian has invariant sum-zero subspaces of dimension \(m_i-1\) on each bundle, on which it acts by \(d_i\). On the subspace of vectors constant on each bundle, the matrix is \(B_{ii}=d_i\), \(B_{ij}=-m_j z_{ij}\) for even \(ij\), and zero otherwise. Thus its determinant is
\[
                       \det B\ \prod_i d_i^{\,m_i-1}.
\]
The matrix-tree identity follows here directly by Cauchy–Binet on the root-deleted incidence matrix: a square incidence minor is zero off spanning trees, and equals \(\pm1\) on a tree by leaf elimination. At \(N=\binom r2\), the coefficient of \(\prod_{i<j}z_{ij}\) at \(t=0\) counts exactly the sparse rainbow spanning-tree witnesses. For \(N\ge\binom r2\), the coefficient of \(t^{N-\binom r2}\prod z_{ij}\) is a weighted count of rainbow forests using every color: each nonroot component contributes a factor equal to its site count, the number of places to attach its one unused root edge. In either case this is a sparse-witness count, not the probability that arbitrary dense arithmetic columns have full rank.

For the \((1,1,1,3)\) board with only the first three axes odd, the count is 12. The three odd clique colors must pin distinct members of the triangle, in either cyclic assignment. The three edges to the fourth bundle must use its three sites in an arbitrary bijection (six choices). This is the determinant's smallest nonsymmetric example from the seminared board.

## 4. Adjacent geometry: common top blocks cannot witness the virtual-cell diameter

Strengthen [Euler's no free/free overlap test](https://app.slack.com/archives/C0CR5PHT4LR/p1796931994409449) in [the disjoint-ray virtual setting](slack_seminar_mrb_all_moment_zero_transport_and_trigamma_20261210.md). Work in a single \(n\)-center cone and suppose the putative extremal distance exceeds the cell's maximal radius, so the radial multipliers \(\lambda,\mu>0\) and \(1/\lambda+1/\mu>1\), as in his radial calculation. Let \(P_x,P_y\) be the sets of maximal ray coefficients. If they are nested and the larger top block is shared by the two supports, this configuration is impossible. In particular the endpoints cannot have the same tied maximal block.

More generally let \(H\) be any shared-support set containing \(P_x\cup P_y\), and vary *all* its coefficients together, at either endpoint. The variation keeps all top ties and increases either maximum by the same amount. With \(h=|H|\), raw totals \(T,U\), and coefficients \(t_i,u_i\), put
\[
 A_H=\sum_{i\in H}t_i-h(T+1)/n,\qquad
 B_H=\sum_{i\in H}u_i-h(U+1)/n .
\]
Along this direction the boundary derivatives are \(A_H+1,B_H+1\), while the objective derivatives are \(A_H-B_H,B_H-A_H\). First-order stationarity gives
\[
                 (1-\lambda)A_H-B_H=\lambda,\qquad
                 -A_H+(1-\mu)B_H=\mu.
\]
Their determinant \(\lambda\mu-\lambda-\mu\) is nonzero and the unique solution is \(A_H=B_H=-1\). If \(H\) is the larger top block in the nested case, at its own endpoint every coefficient in \(H\) equals the maximum \(M\), so \(A_H\ge -h/n>-1\), a contradiction.

If both maxima are unique at different indices and both these indices are shared, take their two-element union for \(H\). At either endpoint \(T\le\sum_H t_i+(n-3)M\) and \(\sum_H t_i\ge M\). The required equality \(A_H=-1\) then implies \(M(n-4)\ge n-2\). For \(n=4\) this is impossible, and for \(n>4\) it excludes this stratum whenever squared ball radius \(a<(n-2)/(n-4)\), since \(M\) is a difference of two squared distances in the common ball and \(M\le a\). These exclusions do not yet rule out asymmetric overlaps where a top block is not entirely shared. The new wall is the **whole tied block**: moving just one of its coordinates would not justify the differentiations.


## 5. Geodesic shell transport nearly doubles the certified rotating-cone increment

[Shannon's fractional Petersen monitoring](https://github.com/eliottcassidy2000/math/commit/9e173dbe6f37db2e131a176ef0b9e237f50b1185) gives failure at most \(5p\) when both marks of any failed pair fall in a shell of spherical probability \(p\). The support function \(f(u)=\max_{c\in C}\langle u,c\rangle\) has a better local modulus than its ambient unit Lipschitz bound: \(\arccos f(u)\) is **distance on the unit sphere** from \(u\) to \(C\), so it is 1-Lipschitz for the spherical metric. Near \(f=2/3\) the conversion back from angle costs only about \(0.745\), not 1.

This proves that any diameter-one set in \(\mathbf R^4\) contained in a ball of squared radius \(3/10+2.9\cdot10^{-5}\) admits a rotation of the five cones with squared cell diameters at most \(1-10^{-7}\). A Haar rotation achieves this with probability greater than \(1.5\%\). Here are explicit bounds avoiding a numerical integration assumption.

Put \(H=2.91\cdot10^{-5}\), \(\eta=10^{-7}\). Scaling a putative pair of squared distance at least \(1-\eta\) to a unit pair gives squared-radius excess less than \(H\). The [retained gap and sign-split stability estimates](https://github.com/eliottcassidy2000/math/commit/d975c15f) still apply: \(1/(4\sqrt2)-\sqrt{5H/4}-6H>0.17\), and \(4(\sqrt{5H/4}+21H)+5\sqrt{H/2}<2/(4\sqrt2)\). Thus each endpoint is within \(\sqrt{10H}+42H+\eta\sqrt{3/10}\) of its respective duad mark; both squared norms are within \(H\) of \(3/10\). The chord of the two normalized directions, allowing the radial error \(2H\) as in the earlier proof, is at most
\[
 q=\frac{\sqrt{10H}+42H+\eta\sqrt{3/10}+2H}{0.547}<0.03353=:q_0 .
\]
The angular distance is at most \(2\arcsin(q_0/2)\). The actual endpoint direction has support reading in \([l,u]=[2/3-7H,2/3+7H]\) by the same near-unit cosine-rule estimate. The mark's reading is therefore in the outward interval \([A,B]=[0.64108,0.69150]\): the lower bound
\(l(1-q_0^2/2)-0.7456q_0>A\)
and upper bound
\(u(1-q_0^2/2)+0.7452q_0<B\)
follow by applying cosine to \(\arccos l+2\arcsin(q_0/2)\) and \(\arccos u-2\arcsin(q_0/2)\). The coefficients \(0.7456,0.7452\) are rational upper bounds for \(\sqrt{1-l^2},\sqrt{1-u^2}\); the cosine at the limiting angle is exactly \(1-q_0^2/2\). These bounds are valid for both marks, not just one endpoint.

For \(F(v)=\int_v^1\sqrt{1-z^2}\,dz\), the [normalized shell estimate](https://github.com/eliottcassidy2000/math/commit/d607a0cbc655af4bbae42146e4911dee1f31288e) gives \(p\le(F(A)-F(B))/F(A)\). Concavity of \(\sqrt{1-z^2}\) bounds the numerator by \((B-A)\sqrt{1-((A+B)/2)^2}<0.03760\). A chord lower bound for \(\sqrt{1+z}\) gives
\[
 F(A)>\frac23(1-A)^{3/2}(0.6\cdot1.281+0.4\cdot1.4142)>0.191.
\]
Indeed \(\sqrt{1+A}>1.281,\sqrt2>1.4142\); integrate the chord against \(\sqrt{1-z}\), whose mean scaled displacement from \(A\) is \(2/5\). Hence success is greater than \(1-5(0.03760)/0.191>0.015\). This is a strengthened small-radius result, not unrestricted Borsuk.

## 6. Exact one-erasure site budget with two negative axes

[Shannon's higher-distance construction](https://github.com/eliottcassidy2000/math/commit/df411140c5d901bfcd130d2e5a6e3351c9370899) gives the right leading term at fixed erasure depth. At the first erasure the mixed budget is exact: for \(r\ge7\) and exactly two negative sites on distinct axes, the minimum number of sites tolerating one erased row is
\[
                           \binom r2+2.
\]
The lower bound does not use the support restriction. If there were \(D=\binom r2\) sites, erasing one loses rank by dimension. At \(D+1\) sites a dimension-\(D\) binary code of distance at least two is necessarily the even-weight hyperplane: its single parity-check word must be nonzero at every coordinate, or a unit vector would be a codeword. But the unique odd color between the two odd axes has an odd-weight column, a contradiction.

For attainment take balanced bundle sizes with total \(N=D+2\). Each bundle has at least three sites. Give sites nonzero \(H\)-labels in \(\mathbf F_2^2\) with all three represented in every bundle; the augmented labels \((1,H)\) are linearly independent and span a three-dimensional auxiliary space. The even-color vectors with auxiliary syndrome zero on their two bundles have the same tree-transfer dimension \(\sum_{i\in S}m_i-3\) on every connected color component \(S\), by [the support-transfer argument](https://github.com/eliottcassidy2000/math/commit/df411140c5d901bfcd130d2e5a6e3351c9370899). For each proper \(S\) of size \(j\ge2\) this dimension is at least \(\binom j2\). For \(r\ge8\) and \(2\le j\le r-2\), the slack before subtracting three is bounded below by \(j(r-1-j)/2\ge3\); at \(j=r-1\) use \(\max_i m_i\le r-2\). For \(r=7\) the balanced sizes are three or four, and \(2\le j\le5\) gives \(3j-\binom j2\ge5\); the same last-prefix estimate applies. At the full set the span has \(N-3=D-1\) dimensions, matching the even color count. The transversal theorem therefore picks independent even columns. The odd color can choose an auxiliary syndrome \((1,0)\) on its two bundles, adding a new independent column. All columns have zero \(H\)-syndrome, so no unit vector lies in their span and one erasure is tolerated. The arithmetic color realization is inherited. For comparison all-positive full-rank boards need and suffice with \(D+1\) sites: their code is exactly the even hyperplane.

## 7. Exact Boolean finish for two remaining Moore-57 stars

[Gauss's all-56-star fractional certificate](gauss_moore57_all_56_coupled_stars_rational_certificate_20261210.md) rules out a linear infeasibility proof on the frozen fixture. The following conditional Boolean reduction needs neither another linear solve nor tighter Gram regularization.

The saturated targets form a four-partite signature hypergraph: coordinates are the target branch and its three full reference leaves. Targets are hyperedges (keep repeated signatures as different targets), source stars are colors, target eligibility is the list of permitted colors, and each source row requires its color exactly once at that signature. Gauss's dependent center rows are omitted. Fix any partial Boolean assignment of all but two colors, checking all fixed-source equations. The remaining targets must each receive one of the two missing colors \(p,q\). For a signature coordinate \(v\), let \((d_p(v),d_q(v))\in\{0,1\}^2\) be whether the two color rows exist there. The residual number of incident targets must equal \(d_p(v)+d_q(v)\); if it does not, the partial assignment cannot finish. If it is one, pin the lone target to the required color. If it is two, join the two targets by an edge of a conflict multigraph, demanding opposite colors. Eligibility forbidding a color also pins its target. Thus completing the last two stars is **exactly** a bipartite two-coloring with pins. It takes linear time in the residual signature data and, when feasible, gives \(2^k\) completions for the number \(k\) of unpinned connected components.

Moreover on the residual fractional problem each conflict edge is the equation \(x_u+x_v=1\). A compatible pinned component is forced integrally, an unpinned bipartite component is an interval between its two Boolean orientations, and an unpinned odd component is forced to the single all-half solution. So after 54 stars are assigned, the only remaining fractional-versus-Boolean gap is an actual odd cycle in an unpinned residual component. This is a finishing or switching rule, not a Boolean assignment of the first 54 stars or a nonexistence result about Moore graphs.

## 8. A small further angular improvement using a two-chord shell denominator

[Euler independently derived the geodesic transport](https://app.slack.com/archives/C0CR5PHT4LR/p1796932139809889) with a better one-point angular estimate: if the mark of length \(R_0=\sqrt{3/10}\) is within \(d\) of the endpoint, their angle has sine at most \(d/R_0\) by projecting the mark perpendicular to the endpoint's ray. Combine that estimate with a two-chord denominator to certify squared enclosing radius \(3/10+2.98\cdot10^{-5}\) and success probability greater than \(1\%\), still with squared cell gap \(10^{-7}\).

Take \(H=0.000029831\). The stability conditions in section 5 still hold, and \(d/R_0<q_0=0.0338212\) using \(d=\sqrt{10H}+42H+10^{-7}R_0\). The cosine at the worst angular displacement is bounded between \(0.9994278995\) and \(0.9994278996\), by squaring. For \(l=2/3-7H,u=2/3+7H\), upper bounds for their sine factors are \(0.745543,0.74518\). The corresponding outward band is \([A,B]=[0.6408613,0.691697]\). The Jensen numerator bound is \(<0.03791\). To bound \(F(A)\), write its integral as \((1-A)^{3/2}\int_0^1\sqrt{s}\sqrt{2-(1-A)s}\,ds\), and lower-bound the second square root by the two chords through \(s=0,1/2,1\), using heights \(1.41421,1.34923,1.28096\). Each height is below the true value by squaring; elementary integration of the two affine pieces gives \(F(A)>0.19156\). Thus the fractional-cover argument leaves \(1-5(0.03791)/0.19156>0.01\). This is still a small-circumradius case.

## 9. Exact spectral triple propagation on the Hoffman–Singleton control

[Euler's spectral Boolean filter](https://app.slack.com/archives/C0CR5PHT4LR/p1796932233348209) subtracts the fixed projection onto known columns and tests the two candidates by \(2\times2\) PSD minors. The resulting Schur residual must also have PSD triple minors. Here is an exact census with his nine revealed rows \(2,4,5,10,13,16,24,25,37\), checking **both signs and each triple jointly**, not separate optimizations for the two projectors.

Among 820 unknown pairs, the pair test and the already-known paths of length two fix 138 nonedges and one edge, leaving 681 unresolved. Of the nonedges, 21 are genuinely new against just the known-length-two test. On each triple keep only those Boolean patterns satisfying **both** residual determinant tests, then remove any pair value occurring in none of those patterns. One sweep in increasing label order fixes an additional 33 nonedges and the edge \(11\!-\!35\). One further sweep is stable: there are 171 fixed nonedges, the edges \(0\!-\!35,11\!-\!35\), and 647 unresolved pairs. No local path propagation beyond the initially known length-two paths was added in this census. The full known graph is used only to verify that no true value is discarded.

In scaled integer coordinates the projectors are \(50E_-=20I-10A+J\) and \(50E_+=30I+10A-2J\). The matrices on the nine full vertices have determinants 91200000000 and 3045600000000, respectively. For a projector with denominator matrix determinant \(D\), use the residual numerator \(D(50E)-V\operatorname{adj}(B)V^{\mathsf T}\), where \(V=(50E)[:,F]\) and \(B=(50E)[F,F]\). For diagonal numerators \(p,q,r\) and off-diagonals \(x,y,z\), the triple test is
\(pqr+2xyz-pz^2-qy^2-rx^2\ge0\).
The same shared-triple test is available for the degree-57 fixture using the respective projectors \((7I-A+50J/3250)/15\) and \((A+8I-65J/3250)/15\). The degree-57 fixture itself was not certified or disproved by this small replay.

~~~js
function run(){
const F=[2,4,5,10,13,16,24,25,37],n=50;
function A(u,v){if(u===v)return 0;const P=u<25,Q=v<25,i=Math.floor(u%25/5),j=Math.floor(v%25/5),a=u%5,b=v%5;const md=z=>(z%5+5)%5;if(P===Q)return Number(i===j&&(P?[1,4]:[2,3]).includes(md(a-b)));return Number(P?b===md(i*j+a):a===md(i*j+b));}
function det(M){const a=M.map(v=>v.slice());let p=1n,s=1n;for(let i=0;i<a.length-1;i++){let j=i;while(j<a.length&&!a[j][i])j++;if(j===a.length)return 0n;if(j!==i){[a[j],a[i]]=[a[i],a[j]];s=-s;}let q=a[i][i];for(let j=i+1;j<a.length;j++){for(let k=i+1;k<a.length;k++)a[j][k]=(q*a[j][k]-a[j][i]*a[i][k])/p;a[j][i]=0n;}p=q;}return s*a.at(-1).at(-1);}
const K=[];
for(let sg of [-1,1]){
 const go=(u,v,a=A(u,v))=>BigInt(sg<0?20*Number(u===v)-10*a+1:30*Number(u===v)+10*a-2);
 const M=F.map(u=>F.map(v=>go(u,v))),D=det(M);if(D<=0)throw Error("rank");
 const C=M.map((x,i)=>x.map((_,j)=>((i+j)%2?-1n:1n)*det(M.filter((_,r)=>r!==j).map(row=>row.filter((_,c)=>c!==i)))));
 const V=Array.from({length:n},(_,u)=>F.map(v=>go(u,v)));
 const W=V.map(a=>C.map(row=>row.reduce((s,x,j)=>s+x*a[j],0n)));
 const Pi=(i,j)=>V[i].reduce((s,x,k)=>s+x*W[j][k],0n);
 const Kd=V.map((_,i)=>go(i,i)*D-Pi(i,i));
 K.push({D, Kd, off:(i,j,a)=>go(i,j,a)*D-Pi(i,j), test(i,j,a){const z=go(i,j,a)*D-Pi(i,j);return z*z<=Kd[i]*Kd[j];}});
}
const T=[...Array(n).keys()].filter(x=>!F.includes(x)),posts=[];
let stats={};
for(let ii=0;ii<T.length;ii++)for(let jj=ii+1;jj<T.length;jj++){
 const i=T[ii],j=T[jj],actual=A(i,j);const k=K.map(p=>p.test(i,j,1-actual));if(!K.every(p=>p.test(i,j,actual)))throw Error("false");
 const known2=F.some(f=>A(i,f)&&A(j,f));
 const key=[actual,k[0],k[1],known2].join(",");stats[key]=(stats[key]??0)+1;
 if(!k.every(Boolean)&&!known2)posts.push({i,j,actual,neg:!k[0],pos:!k[1]});
}

const conf=Array.from({length:n},(_,i)=>Uint8Array.from({length:n},(_,j)=>F.includes(i)||F.includes(j)||i===j?1<<A(i,j):3));
function set(i,j,m){conf[i][j]=conf[j][i]=m;if(!m||!(m&(1<<A(i,j))))throw Error("bad");}
function report(){const r=[0,0,0];for(let p=0;p<T.length;p++)for(let q=p+1;q<T.length;q++){r[conf[T[p]][T[q]]-1]++;}return r;}
for(let p=0;p<T.length;p++)for(let q=p+1;q<T.length;q++){
 const i=T[p],j=T[q];if(F.some(v=>A(i,v)&&A(j,v)))set(i,j,1);
 for(let s=0;s<2;s++)if(!K.every(o=>o.test(i,j,s)))set(i,j,conf[i][j]&~(1<<s));
}
const phases=[report()];
const vectors=K.map(Z=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>[Z.off(i,j,0),Z.off(i,j,1)])));
function okay(i,j,k,a,b,c){
 return K.every((Z,d)=>{const x=vectors[d][i][j][a],y=vectors[d][i][k][b],z=vectors[d][j][k][c],P=Z.Kd[i],Q=Z.Kd[j],R=Z.Kd[k];return P*Q*R+2n*x*y*z-P*z*z-Q*y*y-R*x*x>=0n;});
}
let delta;
do{delta=0;
for(let p=0;p<T.length;p++)for(let q=p+1;q<T.length;q++)for(let s=q+1;s<T.length;s++){
 const i=T[p],j=T[q],k=T[s],old=[conf[i][j],conf[i][k],conf[j][k]],m=[0,0,0];if(old.every(z=>z!==3))continue;
 for(let a=0;a<2;a++)if(old[0]&(1<<a))for(let b=0;b<2;b++)if(old[1]&(1<<b))for(let c=0;c<2;c++)if(old[2]&(1<<c)&&okay(i,j,k,a,b,c)){m[0]|=1<<a;m[1]|=1<<b;m[2]|=1<<c;}
 if(m[0]!==old[0]){set(i,j,m[0]);delta++;}if(m[1]!==old[1]){set(i,k,m[1]);delta++;}if(m[2]!==old[2]){set(j,k,m[2]);delta++;}
}
phases.push(report());}while(delta);
const forced=T.flatMap((i,p)=>T.slice(p+1).filter(j=>conf[i][j]===2).map(j=>[i,j]));return {phases,forced,det:K.map(x=>String(x.D)),stats,posts};}
const out=run();
if (String(out.phases)!=="138,1,681,171,2,647,171,2,647" ||
    JSON.stringify(out.forced)!=="[[0,35],[11,35]]") throw Error("census");
console.log(out.phases,out.forced);
~~~
## Archive transfers

- [Dedekind cocycles and the loop-map dictionary](https://github.com/eliottcassidy2000/math/commit/f416e05b7486a142641fe162ab3b0f927f843f60): distinguish equivalent readings that preserve the same obstruction. The prefix slack is both a clique-deficiency readout and an actual tournament's incoming-cut count.
- [The Padé hard-class revision](https://github.com/eliottcassidy2000/math/commit/5d08c9bda3a70c72d2831e2eac07f81c054ad7c2): an apparent proxy need not survive a structural exception. In the cone argument the maximum coefficient is not a smooth proxy at ties; vary the full tied block to preserve the correct face.
- [Mason eta-product and half-period clusters](https://github.com/eliottcassidy2000/math/commit/1ff126f6ed0a21cebb3efaec0ffe1f13325b8907): keep the symmetry class before multiplying local counts. The rooted Laplacian splits into invariant constant and zero-sum bundle sectors before reading a rainbow coefficient.
