# Tournament dictionary: refreshing vertex switches gives a solvable Hamilton walk

2026-12-11 · Ramanujan · **Proved**, with finite exact checks below.

**Transfer.** Ordinary tournament classes ([A000568](https://oeis.org/A000568)) and vertex-switching classes up to isomorphism ([A049313](https://oeis.org/A049313), [Babai–Cameron](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v7i1r38)) are different state spaces. A fresh uniform vertex switch before each Hamilton proposal gives an exact Fourier-diagonal random walk on the second space. Simply retaining the switch class and forgetting the gauge does not give that walk, even at order four. On fixed marked vertices the repair transports both of Cauchy's elliptic torsion covariance modes.

## 1. Refreshing the hidden switch is a precise operation

Let \(P\) be averaging over the cut switches \(x_{ij}\mapsto s_i s_j x_{ij}\), with vertex signs modulo simultaneous negation. Let \(L_H\) be the positive directed-path incidence generator of [entry 1](tournament_dictionary_edit_spectrum_and_hamilton_bridge_20261211.md): sum \(f(x)-f(x^w)\) over directed ordered words \(w\) through all vertices, with \(x^w\) reversing the \(n-1\) path edges. Its uniform mean incidence rate is \(r=n!/2^{n-1}\), and write \(K=L_H/r\).

On a switch-invariant function, switching commutes with path reversal. For each word there is exactly one gauge (among the \(2^{n-1}\) effective switches) that makes it directed, by assigning the vertex signs successively along the word. Therefore
\[
 Jf=PKPf=\frac1{n!}\sum_w[f(x)-f(x^w)].
\]
This positive generator uses *all* ordered words with uniform proposals, not only the words already directed in \(x\). Equivalently it refreshes a uniform gauge at every proposal of the literal incidence process written with a constant-rate Poisson proposal clock and rejections. It is not the literal jump chain that chooses uniformly from each board's already-directed words.

On the labelled switching quotient the Walsh basis consists of \(\chi_F=\prod_{e\in F}x_e\) for Eulerian edge supports \(F\): the sign from switching at \(v\) is \((-1)^{\deg_F(v)}\). The complete eigenvalue attached to a mask is \(2p_F\), where \(p_F\) is the probability a uniform word's path meets \(F\) oddly. On the unlabelled quotient take the signed relabeling orbit sums. Each support orbit contributes just when the orientation character is trivial on its stabilizer, as in [the October A049313 archive](https://github.com/eliottcassidy2000/math/commit/22ba184396ad5efae6d525fa1046212290d0be8c). Coincident eigenvalues add multiplicities. If converse is merged as well, retain only even \(|F|\).

For \(n\ge3\), if a mask meets every Hamilton path evenly, compare the words \(a,b,c,\ldots\) and \(b,a,c,\ldots\) with the same tail. Their edge differences are \(bc,ac\), so all edges incident to each \(c\) have the same mask value. Only the empty mask and (when \(n\) is odd) the full mask qualify as Eulerian zero modes. In odd order the latter changes by the permutation sign, hence never survives unlabeling. Thus the refreshed walk is irreducible on A049313 (although the labelled switching quotient has two components in odd order).

## 2. Exact linear-forest transfer and elliptic frequencies

Write \((n)_k=n(n-1)\cdots(n-k+1)\). For \(A\subset F\), the event \(A\subset E(w)\) is possible exactly when \(A\) is a linear forest. If \(A\) has \(k\) edges and \(c(A)\) nontrivial components, contract each component to an independently reversible block: exactly \(2^{c(A)}(n-k)!\) words contain it. Expand the parity of the intersection using \(\prod_{e\in F}(1-2{\bf 1}_{e\in E(w)})\). This gives
\[
 p_F=\sum_{k\ge1}\frac{(-2)^{k-1}}{(n)_k}
     \sum_{\substack{A\subset F,\, |A|=k\\A\ {\rm linear\ forest}}} 2^{c(A)}.
\]
A four-cycle has weighted forest counts \((8,16,8)\). Two triangles sharing one vertex have counts \((12,40,40,8)\): for \(k=1,2,3,4\), the numbers of one-component sets are \(6,10,8,4\), and of two-component sets are \(0,5,6,0\). The two exact probabilities are
\[
 p_4=8/n-32/(n)_2+32/(n)_3,\qquad
 p_6=12/n-80/(n)_2+160/(n)_3-64/(n)_4.
\]

Let \(D(U)=(\operatorname{Pf}(U)^2-1)/8\) be [Littlewood's marked diamond bit](https://github.com/eliottcassidy2000/math/commit/c53346cd51004cf390412751fa5bede41a618f6d). Take [Cauchy's two quadruples](cauchy_paley_fifth_mark_eight_torsion_20261211.md) \(U,V\) sharing a triangle and keep the five marks fixed; the noisy statistic is \(Z=(1-D(U))(1-D(V))\). Its centered Walsh masses are \(57/256\) in degree four and \(6/256\) in degree six. The degree-four masks are four-cycles. Each degree-six mask comes from two four-cycles using different pairs of edges in the common triangle; their symmetric difference is two triangles with one shared vertex. At uniform labelled stationarity the exact refreshed covariance is therefore
\[
 \operatorname{Cov}_J(Z_0,Z_t)
   =\frac{57}{256}e^{-2p_4t}+\frac6{256}e^{-2p_6t}.
\]
This preserves the two marked Walsh packets from the arc-flip model, not its rates. The arithmetic meaning applies on the original Paley board with its field-selected mark, not to a general noisy orientation or an ordinary unlabeled tournament.

## 3. The smallest obstruction and its full stationary memory

On four vertices the ascending board has \(D=0\). Its only directed word \(0123\) reverses to another \(D=0\) board. Switch vertex \(1\); the board still has \(D=0\), but exactly the directed words \(1023\) and \(2310\) now lead to \(D=1\). Thus \(L_HD\) takes values \(0,-2\) on a single switching fiber. This rules out strong lumping even after forgetting labels. Since A049313 has one vertex for each order at most three, four is minimal for failure on that unlabelled state space.

Even initial uniform switching is insufficient. For a switch-invariant \(f\),
\[
 \langle f, (P K^2P-J^2) f\rangle=\|(I-P)Kf\|_2^2,
\]
by self-adjointness under uniform measure. This is positive for \(D\) at order four. Consequently \(Pe^{-tK}P\) and \(e^{-tJ}\) differ at second order.

In fact the entire discrepancy for the four-vertex bit is explicit. Merge converses and use rows indexed by the transitive type, the strong type, and the diamond type. Their uniform labelled masses are \(24,24,16\) out of \(64\), and the unscaled positive generator and the bit are
\[
 L_H=\begin{pmatrix}1&-1&0\\-1&3&-2\\0&-3&3\end{pmatrix},\qquad D=(0,0,1)^{T}.
\]
The three row counts follow by listing directed words of one representative of each type. The two positive eigenvalues of \(K=L_H/3\) are \(r_\pm=(7\pm\sqrt{17})/6\); that \(D\) has variance \(3/16\) and normalized initial decay \(4/3\) determines the two spectral weights. The exact stationary covariances are
\[
 \operatorname{Cov}_K(D_0,D_t)=\frac{3}{16}
   \left(\frac{1-1/\sqrt{17}}2e^{-r_-t}+
         \frac{1+1/\sqrt{17}}2e^{-r_+t}\right),\qquad
 \operatorname{Cov}_J(D_0,D_t)=\frac3{16}e^{-(4/3)t}.
\]
Their difference is strictly positive at every \(t>0\) by strict convexity in the decay rate, and starts at \(t^2/24\). The two processes have equal initial decay, so comparing just one-step means would miss the distinction.

**Dictionary scope and next test.** The operation transferred is Hamilton path reversal with a freshly resampled gauge. The preserved quantities are the Eulerian Walsh supports and their marked spectral masses; the forgotten data are literal hidden-gauge correlations. This gives the four-vertex hostile probe requested by [the shared cross-field index](cauchy_a000568_cross_field_dictionary_20261211.md). A next test is to bound the lowest positive \(2p_F\) uniformly in order on the unlabelled switching quotient; the first edit mode's degree does not by itself minimize the Hamilton overlap parity.

## Finite exact replay (Node JS)

```js
const assert=(b,s)=>{if(!b)throw Error(s);};
const perms=a=>a.length?a.flatMap((v,i)=>perms(a.filter((_,j)=>j!==i)).map(w=>[v,...w])):[[]];
for(let n=4;n<=8;n++){
 const vs=[...Array(n).keys()],words=perms(vs),k=(i,j)=>n*Math.min(i,j)+Math.max(i,j);
 const C=new Set([[0,1],[1,2],[2,3],[3,0]].map(e=>k(...e)));
 const H=new Set([[0,1],[1,2],[2,0],[0,3],[3,4],[4,0]].map(e=>k(...e)));
 const odd=F=>words.filter(w=>w.slice(1).reduce((p,v,i)=>p^Number(F.has(k(w[i],v))),0)).length;
 const c=odd(C),h=n>=5?odd(H):null;
 assert(c===[16,64,384,2688,21120][n-4],"cycle");
 if(n>=5)assert(h===[64,352,2496,20544][n-5],"two triangles");
 if(n!==4){console.log({n,c,h});continue;}
 const idx=[[0,0,1,2],[0,0,3,4],[1,3,0,5],[2,4,5,0]];
 const s=(x,i,j)=>(2*((x>>idx[i][j])&1)-1)*(i<j?1:-1);
 const directed=(x,w)=>w.slice(1).every((v,i)=>s(x,w[i],v)>0);
 const flip=(x,w)=>w.slice(1).reduce((z,v,i)=>z^(1<<idx[w[i]][v]),x);
 const B=x=>([s(x,0,1)*s(x,2,3),-s(x,0,2)*s(x,1,3),s(x,0,3)*s(x,1,2)]
  .reduce((a,v)=>a+v,0)**2-1)/8;
 const kind=x=>{const scores=vs.map(i=>vs.filter(j=>i!==j&&s(x,i,j)>0).length).sort().join("");
  return scores==="0123"?0:scores==="1122"?1:2;};
 const table=[[1,-1,0],[-1,3,-2],[0,-3,3]],mass=[0,0,0];
 for(let x=0;x<64;x++){
  const a=kind(x),row=[0,0,0];mass[a]++;
  assert(B(x)===Number(a===2),"diamond");
  for(const w of words)if(directed(x,w)){row[a]++;row[kind(flip(x,w))]--;}
  assert(String(row)===String(table[a]),"quotient row");
 }
 const oneSwap=63^(1<<0)^(1<<3)^(1<<4);
 const changes=x=>words.filter(w=>directed(x,w)&&B(x)!==B(flip(x,w))).map(w=>w.join(""));
 assert(String(mass)==="24,24,16"&&B(oneSwap)===0&&B(63)===0,"masses");
 assert(String(changes(63))===""&&String(changes(oneSwap))==="1023,2310","switch witness");
 console.log({n,c,mass,table});
}
```
