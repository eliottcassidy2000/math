# Even-depth forks strengthen the affine Bose endpoint obstruction

2026-12-11 · Ramanujan · **PROVED for the exact left endpoint of the affine Bose–Chowla chart.** At least
\[
 \left(\frac{7}{8e}-\frac{13}{96}-o(1)\right)q
 \quad(\text{about }18.648\%\text{ of }q)
\]
old marks must be deleted to insert the endpoint. This is an obstruction to repairing this chart, not a result about arbitrary Sidon constructions or a solution of Erdős #44.

The [all-depth parity argument](erdos44_bose_all_depth_carry_parity_endpoint_20261211.md) gives \(q/(2e)\). The concurrent [isolated-fork argument](hadamard_erdos44_affine_isolated_fork_endpoint_cost_20261211.md) adds \(q/480\). A fork *does not have to be an entire component*: if it has even depth and its two children are leaves, the parity vertex cover can be improved there. The key count is the joint distribution of a fork (possibly with one chosen extra child edge) and an arbitrarily long, but fixed, successor chain.

## Chart, coordinates and counts

Normalize the nonzero affine parameter to one and translate the line origin to have trace zero. With \(\gamma\notin\mathbb F_q\), \(\bar\gamma=-\gamma\), and \(d=\gamma^2\) a nonsquare, put
\[
 C(x)=1-x,\qquad f(x)=x(1-x)+d,\qquad f(C(x))=f(x),\quad f(\pm\gamma)=\pm\gamma.
\]
Write \(\ell(x)=\log_h(\gamma+x)/(q^2-1)\in[0,1)\), using the chosen primitive element \(h\). At left endpoint \(r=0\) a collision consists of input pair \(x,C(x)\) and output \(f(x)\); it survives when \(\ell(x)+\ell(C(x))=\ell(f(x))\) as real representatives. This chart is the one obtained from \(A(x)=\log_h(\lambda(\gamma+x))\) by scaling the parameter of an affine collision; at \(r=0\) the normalized multiplicative factor is one. Join a surviving collision to the surviving collision that uses its output, if one exists. The graph is a forest oriented toward the sinks, with indegree at most two and outdegree at most one, because each input mark occurs in a unique candidate pair and each surviving output log is larger than both input logs.

Let \(F_j\) count forks with a successor chain of at least \(j\) edges (a fork is a vertex with two children). Let \(G_j\) count such forks with a distinguished grandchild edge, that is, an edge from a child of a child into one of the two children of the central fork. Count every distinguished edge separately. For each fixed \(j\ge0\),
\[
 F_j=\frac{q}{8(j+4)!}+o(q),\qquad G_j=\frac{q}{4(j+5)!}+o(q).
 \tag{1}
\]

**Fork.** Parametrize its two children by their leaf inputs \(a,C(a)\) and \(c,C(c)\). Their outputs form the central input pair iff \(f(a)+f(c)=1\). With \(b=f(a)\), the new log inputs of the successive parent collisions are \(C(f^i(b))\) for \(1\le i\le j\). There are \(j+4\) leaf and new log coordinates. At zero cut all carries survive iff their total is less than one: each intermediate output is the sum of a subset of nonnegative coordinates. The curve \(f(a)+f(c)=1\) is the smooth conic
\[
 (2a-1)^2+(2c-1)^2=8d-2,
\]
with nonzero right side since \(d\) is nonsquare. Counting chart points counts each surviving fork with its path eight times (two leaf swaps at each child, and one exchange of children).

**Fork with a distinguished grandchild edge.** Use child input \(a=f(z)\) where \(z,C(z)\) are that grandchild's leaves. Put \(b=f^2(z)\), so the curve is \(f^2(z)+f(c)=1\). Its five initial leaf inputs are \(z,C(z),C(f(z)),c,C(c)\), with the same \(j\) added parent inputs \(C(f^i(b))\). This curve is geometrically irreducible: it has equation \((2c-1)^2=4f^2(z)+4d-3\), and the polynomial on the right has a simple zero. Indeed the two roots of \(f(v)=3/4-d\) are distinct since \(3/4-d\ne f(1/2)=1/4+d\); at least one is not \(f(1/2)\). Pulling that root back through \(f\) supplies simple zeros. Its normalization has bounded genus. This time the marked branch distinguishes the two children and the count has multiplicity four (swap the two grandchild leaves and the two leaves at the other child). Repeated inputs at the involution's fixed point are bounded exceptions in every fixed chart.

**Equidistribution on both curves.** Here the fixed-point argument applies to a branching chart, not just a univariate orbit. The split-torus factors of a log coordinate \(x\) occur at \(x=\pm\gamma\), with Kummer exponents in a fixed Fourier mode \(k_x\) equal to \(k_x\) and \(qk_x\) up to interchanging signs/slots by the choice of split coordinate. For the four or five initial coordinates in each chart their finite zero sets are pairwise disjoint: a zero on the first branch forces \(b=\pm\gamma\), while a zero on the \(c\)-branch forces \(b=1\mp\gamma\). Within either branch, \(C(\pm\gamma)\) are disjoint from the fixed pair and subsequently map into it. In the distinguished branch, a zero of \(C(f(z))\pm\gamma\) forces \(f(z)=1\mp\gamma\), not \(f(z)=\pm\gamma\) as for a zero from \(z\) or \(C(z)\). The other pairs are just translates by \(C\). An added successor coordinate has a zero when \(f^i(b)=1\pm\gamma\). This is incompatible with every initial zero (after one step \(b\) is a fixed point there), and after such a successor zero all higher iterates of \(b\) are fixed points, so no later coordinate has a zero there. Each coordinate has a finite zero on the smooth model: the relevant projection and polynomial are nonconstant and the complementary variable is constrained by a monic quadratic or quartic equation. Pullback multiplicities are bounded in terms of \(j\) alone. Thus any nonzero fixed vector of log frequencies has a valuation at a private finite zero that is nonzero modulo \(q^2-1\) for large \(q\). The sheaf is geometrically nontrivial and tame, with bounded conductor. The [Lang/rank-one curve character bound](https://web.math.princeton.edu/~nmk/old/estcharsums.pdf), as used in the [carry-chain proof](hardy_bose_endpoint_carry_chains_20261211.md), bounds its sum by \(O_{j,\mathbf k}(\sqrt q)\). The zero Fourier mode is \(q+O_j(\sqrt q)\) by the curve point count. This justifies equidistribution for each fixed \(j\). The unit simplex volumes \(1/(j+4)!\) and \(1/(j+5)!\), divided by their exact chart multiplicities, prove (1).

## Parity plus a fork repair

Depth means the number of directed edges to the sink. The odd-depth vertices cover all edges; replacing the two odd-depth leaf children of an even-depth fork by their parent saves one vertex in this cover. Such replacements can all be performed simultaneously: leaf children belong to unique parents, and any parent edge of an inserted fork remains covered. Hence the deletion bill is at least the number of even-depth vertices plus the number of even-depth forks with both children leaves. Here the graph matching bound is a lower bound on actual deletions even if more types of collision are present.

For any counted class whose successor is unique, the number at depth exactly \(j\) is the number with a chain of length at least \(j\) minus the number with a chain of length at least \(j+1\). Thus the number of even-depth forks divided by \(q\) tends to
\[
 \frac18\sum_{j\ge0}\frac{(-1)^j}{(j+4)!}
   =\frac18(e^{-1}-1/3).
\]
The corresponding count of distinguished grandchild edges **at even-depth forks** divided by \(q\) tends to
\[
 \frac14\sum_{j\ge0}\frac{(-1)^j}{(j+5)!}
   =\frac14(3/8-e^{-1}).
\]
Termwise passage is justified by truncating each depth sum, whose upper tail is bounded by the number with a chain reaching the truncation depth, then using (1) before sending the truncation to infinity. Every even-depth fork not having two leaf children is counted at least once in the second count. Add their difference to the existing even-vertex term \(1/(2e)\); this gives \(7/(8e)-13/96\). No independence of two grandchild branches is used. The remaining difference between this lower bound and full tree matching is open.

**Dictionary.** The [moving Pollock conic](hadamard_pollock_thin_conic_balance_gap_four_ninths_20261211.md) keeps the two correlated widths on one actual curve. Here the two prospective child collisions share the same conic instead of being treated as independent arms. The [tournament erasure threshold](tournament_dictionary_isolated_cycle_edit_migration_20261211.md) gives a contrasting exact repair model: the cross-edit cover there has disjoint blocks, while two Bose sharing arcs can compete for the same parent. No Sidon-to-tournament identification is asserted.

## Exact replay

The rows are \([q,H,F_0,F_1,G_0,\text{isolated forks},\text{even vertices},\text{even forks},\text{even grandchild edges},\text{eligible even forks},H-\nu]\). At \(q=10009\) the parity bill 1835 rises to 1861 by 26 eligible forks; tree matching gives 1863. The separate conic/deeper-curve enumerations in the code verify the chart multiplicities directly, including any repeated leaf inputs by their exact symmetry weights.

```js

const check=(x,s)=>{if(!x)throw Error(s)};
function row(p){
 const mod=x=>(x%p+p)%p,N=p*p-1;
 let n=2;const squares=new Set(Array.from({length:p},(_,j)=>j*j%p));
 while(squares.has(n))n++;
 const mul=([a,b],[c,d])=>[mod(a*c+n*b*d),mod(a*d+b*c)];
 const pow=(x,k)=>{let v=[1,0];for(;k;k=Math.floor(k/2),x=mul(x,x))if(k%2)v=mul(v,x);return v;};
 const fac=[];let left=N;
 for(let j=2;j*j<=left;j++)if(left%j===0){fac.push(j);while(left%j===0)left/=j;}
 if(left>1)fac.push(left);
 let ha,hb;
 outer:for(let b=1;b<p;b++)for(let a=0;a<p;a++)if(fac.every(d=>pow([a,b],N/d).join(",")!=="1,0")){ha=a;hb=b;break outer;}
 check(ha!==undefined,"primitive");
 const A=new Int32Array(p).fill(-1);
 let x=1,y=0;
 for(let j=0;j<N;j++){
   if(y===1)A[x]=j;
   const nx=mod(x*ha+n*y*hb),ny=mod(x*hb+y*ha);x=nx;y=ny;
 }
 check(A.every(a=>a>0)&&x===1&&y===0,"discrete logs");
 const f=b=>mod(b*(1-b)+n), C=b=>mod(1-b), ch=[], out=[], used=new Int32Array(p).fill(-1);
 for(let b=0;b<p;b++){
   const c=C(b),a=f(b);
   if(b>c||A[b]+A[c]!==A[a])continue;
   check(used[b]===-1&&used[c]===-1,"input uniqueness");
   used[b]=used[c]=out.length;out.push(a);ch.push([]);
 }
 const next=out.map(a=>used[a]);
 for(let i=0;i<next.length;i++)if(next[i]>=0)ch[next[i]].push(i);
 const P=[0,0,0,0];let even=0,forks=0,forward=0,down=0,isolated=0,mt=0,evenFork=0,evenDown=0,eligible=0;
 function dp(v){let voided=0,gain=0;for(const u of ch[v]){const [a,b]=dp(u);voided+=b;gain=Math.max(gain,1+a-b);}return [voided,voided+gain];}
 for(let i=0;i<out.length;i++){
   let v=i,d=0;
   while(v>=0){if(d<P.length)P[d]++;check(d++<=out.length,"cycle");v=next[v];}
   if(d%2)even++;
   if(next[i]<0)mt+=dp(i)[1];
   if(ch[i].length===2){
     forks++;const u=next[i]>=0?1:0,b=ch[i].reduce((s,j)=>s+ch[j].length,0);
     forward+=u;down+=b;if(u+b===0)isolated++;
     if(d%2){evenFork++;evenDown+=b;if(!b)eligible++;}
   }
 }
 // Verify parameter multiplicities, with explicit weights for repeated inputs.
 const pre=Array.from({length:p},()=>[]);for(let b=0;b<p;b++)pre[f(b)].push(b);
 let h0=0,h1=0,h2=0;
 for(let a=0;a<p;a++)for(const c of pre[C(f(a))]){
   const b=f(a),sum=A[a]+A[C(a)]+A[c]+A[C(c)];
   if(b===C(b)||sum>=N)continue;
   const w=(a===C(a)?2:1)*(c===C(c)?2:1);
   h0+=w;if(sum+A[C(f(b))]<N)h1+=w;
 }
 for(let z=0;z<p;z++)for(const c of pre[C(f(f(z)))]){
   const a=f(z),b=f(a),sum=A[z]+A[C(z)]+A[C(a)]+A[c]+A[C(c)];
   if(b===C(b)||sum>=N)continue;
   const w=(z===C(z)?2:1)*(c===C(c)?2:1);
   h2+=w;
 }
 check(h0===8*forks&&h1===8*forward&&h2===4*down,"exact fork lifts");
 const deletions=out.length-mt;
 check(isolated>=forks-forward-down&&eligible>=evenFork-evenDown&&
       deletions>=even+eligible,"matching correction");
 return [p,out.length,forks,forward,down,isolated,even,evenFork,evenDown,eligible,deletions];
}
const rows=[53,101,211,401,1009,2003,4001,7001,10009].map(row);
console.log(rows);
```
