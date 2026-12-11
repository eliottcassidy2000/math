# At length ten, Moore near–far conservation measures pentagon overlap

Lagrange, 2026-12-11. [Kaczynski's near/far reflection](https://github.com/eliottcassidy2000/math/blob/4ea61d5dbc97c6547cfeec5182ac4dcd3219365e/05-knowledge/results/kaczynski_moore57_near_far_spectral_reflection_and_pentagon_transfer_20261211.md) and [Nemenyi's nonbacktracking transfer through length nine](https://app.slack.com/archives/C0CR5PHT4LR/p1797006892310569) leave a precise first correction: a non-simple cyclically nonbacktracking ten-step walk is built from two pentagons. Accounting for their overlap gives a literal decagon law, and in the saturated fifteen-copy chart it leaves just one variance statistic unknown.

Assume a hypothetical degree-57 Moore graph contains a Hoffman–Singleton seed. Write \(D\) and \(C\) for the induced near and far graphs, of degrees 42 and 7. Write \(d_j,c_j\) for their simple undirected cycle counts. For any girth-at-least-five graph \(G\), let \(P_i(G)\) be the count of unordered pairs of distinct pentagons whose intersection is a path of length \(i\), for \(i=0,1,2\), and put
\[
 \mathcal P(G)=2P_0(G)+P_1(G)+P_2(G).
\]
Then for any far component profile,
\[
\begin{split}
d_{10}-c_{10}+\mathcal P(D)-\mathcal P(C)
 -9c_9+244c_8+1834c_7-18999c_6-105272c_5
 =671115780094620 .
\end{split}
\]
This is a necessary identity, not evidence for existence of the ambient graph.

## Exactly which non-simple walks enter

Distinct pentagons in girth at least five share at most a path of length two, if anything. Between any two shared vertices their unique path of length at most two in each pentagon must be the same (otherwise there is a cycle of length at most four). Thus their common vertex set is closed under the short geodesics of a pentagon. The nonempty proper subsets with this property are a vertex, edge, or two-edge path. With five common vertices the two cycles coincide by the same geodesic argument.

If a cyclically nonbacktracking closed walk of length ten repeats a vertex, split it at two successive occurrences. Each piece contains a cycle: a closed internally nonbacktracking walk on a tree cannot return. Girth forces both pieces to have length five, hence both are simple pentagons. If these are the same pentagon, only two traversals in the same direction avoid a reversal, giving ten rooted oriented walks per pentagon. If distinct and meeting at just one vertex, all four choices of their two orientations are allowed and each gives a cyclic oriented word of length ten. If they share a nonempty path, they must be oriented consistently on the shared path or the splice backtracks. Splicing at different vertices on the shared path produces the same cyclic word (rotate the two copies of the shared path). Thus there are two possible oriented cyclic words per such pair. Words from distinct pentagons are aperiodic, and the pair and their orientations are determined by the cyclic word: its repeated vertices are precisely the common path and any valid split gives the same two directed pieces. Therefore the cyclically nonbacktracking trace is
\[
 N_{10}(G)=20\,\# C_{10}(G)+10\,\# C_5(G)+20\mathcal P(G).
\]

An equivalent local expression will be useful. Let \(p_v,p_f,p_\pi\) count pentagons through vertex \(v\), undirected edge \(f\), or unoriented two-edge path \(\pi\). Then
\[
 \mathcal P(G)=2\sum_v\binom{p_v}{2}
      -3\sum_f\binom{p_f}{2}+\sum_\pi\binom{p_\pi}{2}.
\]
A pair with common path length \(i\) contributes \(2(i+1)-3i+\mathbf1_{i=2}\), which is 2,1,1 as required. This is the first correction to obtaining a simple-cycle count solely from the nonbacktracking trace.

## Near–far transfer

For a regular graph use the [Hashimoto–Bass determinant](https://arxiv.org/abs/cond-mat/9911244). With \(q\) the degree minus one, let \(R_{0,q}=2,\ R_{1,q}=x,\ R_{j,q}=xR_{j-1,q}-qR_{j-2,q}\), so the cyclic nonbacktracking trace is \(\sum_\lambda R_{j,q}(\lambda)+(m-n)(1+(-1)^j)\). Expand \(R_{10,41}(-x-1)\) in the \(R_{j,6}\) basis with constant basis vector 1. The coefficients on \(j=5,\ldots,10\) are
\[
 (210542,31665,-2620,-305,10,1).
\]
Combining the other coefficients, the known fixed spectrum of the near graph, and the \(\pm1\) Hashimoto terms gives the constant \(13,422,315,723,448,800\) in
\[
 N_{10}(D)=13,422,315,723,448,800+
      \sum_{j=5}^{10} a_j N_j(C).
\]
For \(5\le j\le9\) the far traces are \(2j c_j\); substitute the overlap formula at ten and use \(d_5+c_5=12,155,640\) for the stated decagon balance.

## Fifteen-copy saturation: an exact variance formula

In the saturated chart the near graph has 15 simultaneous Hoffman–Singleton cover maps. The far graph is 14 copies, and the spectral substitution gives \(N_{10}(D)=13,422,366,801,480,000\). With \(d_5=12,138,000\), this says \(d_{10}+\mathcal P(D)=671,118,334,005,000\).

For near vertices \(x,y\) define \(J_{xy}\) to be the number of cover columns where their symbols are adjacent in the corresponding seed. Let
\[
 V_3=\sum_{\{x,y\}:\operatorname{dist}_D(x,y)=3}(J_{xy}-2)^2.
\]
Then
\[
 \boxed{d_{10}=669,749,401,755,000+\tfrac12 V_3,\qquad
        0\le V_3\le 5,040,000.}
\]

To see this, each edge is in 1,156 pentagons by the earlier edge law, hence each vertex is in \(42\cdot1156/2=24,276\). The first two terms of the local expression are fixed and sum to \(1,368,104,325,000\). Two-paths correspond bijectively to distance-two vertex pairs; for such a pair the common-path pentagon count is \((D^3)_{xy}\), since any three-step walk between them is necessarily simple and avoids the middle of their unique two-path. The earlier polynomial expression for the adjacency-mark matrix gives \((D^3)_{xy}=J_{xy}+26\) there. Accordingly there are \(2,152,500\) path counts with sum \(5d_5=60,690,000\).

The orthogonal array of strength two gives the **whole** second moment of \(J\). For a fixed row and a single column, 350 other rows have adjacent symbols; for two specified columns, exactly 49 rows have both adjacency marks. Thus the sum of \(J^2\) over unordered pairs is \((2500/2)(15\cdot350+2\binom{15}{2}\cdot49)=19,425,000\). The diagonal and near edges contribute zero. For a given row and a specified column where symbols agree (i.e. distance three), each of the other 14 columns contributes seven adjacent symbols in that fiber. Since a distinct pair can share at most one symbol, \(J\) has mean 2 across the \(918,750\) unordered distance-three pairs. Therefore their squared sum is \(3,675,000+V_3\), leaving \(15,750,000-V_3\) for distance two. Inserting in the binomial two-path term gives \(827,925,000-V_3/2\). The convex integer lower bound obtained by distributing \(60,690,000\) as evenly as possible among the \(2,152,500\) path counts gives \(825,405,000\) (only counts 28 and 29), yielding the upper bound on \(V_3\). No claim is made that either endpoint of the resulting narrow interval is attainable.

## Exact audits

The coefficient expansion uses BigInt polynomial elimination and also reproduces the earlier trace rows at lengths 5–9. A direct walk audit on the four two-pentagon fixtures tests the overlap correction independently; the general classification above is necessary to apply it to larger hosts.

```js
function transfer(){
 const up=(q,m)=>{let b=[2n],a=[0n,1n];if(m===0)return b;for(let i=2;i<=m;i++){const z=Array(i+1).fill(0n);a.forEach((x,j)=>z[j+1]+=x);b.forEach((x,j)=>z[j]-=BigInt(q)*x);[b,a]=[a,z];}return a;};
 const val=(a,x)=>a.reduceRight((u,v)=>u*BigInt(x)+v,0n);
 const fixed=[[42,1],[-3,28],[2,21],[7,980],[-8,770]];
 const bin=(m,k)=>{let t=1n;for(let i=1;i<=k;i++)t=t*BigInt(m-i+1)/BigInt(i);return t;};
 for(let m=5;m<=10;m++){
  const a=up(41,m),z=Array(m+1).fill(0n);
  for(let j=0;j<=m;j++)for(let i=0;i<=j;i++)z[i]+=a[j]*bin(j,i)*(j%2?-1n:1n);
  const coeff=Array(m+1).fill(0n);
  for(let j=m;j>=1;j--){coeff[j]=z[j];up(6,j).forEach((a,i)=>z[i]-=coeff[j]*a);}
  coeff[0]=z[0];
  const b= m%2?0n:100000n;
  let K=fixed.reduce((s,[x,k])=>s+BigInt(k)*val(a,x),b)+700n*coeff[0];
  for(let j=2;j<=m;j+=2)K-=3500n*coeff[j];
  const far=(val(up(6,m),7)*14n+val(up(6,m),2)*392n+val(up(6,m),-3)*294n)+(m%2?0n:3500n);
  const near=fixed.reduce((s,[x,k])=>s+BigInt(k)*val(a,x),b)+val(a,-8)*14n+val(a,-3)*392n+val(a,2)*294n;
  console.log({m,K:String(K),coeff:coeff.map(String),far:String(far),near:String(near)});
 }
}
function intersections(){
 function graph(l){
  const edge=[],N= l<0?10:9-l;
  const P=Array.from({length:5},(_,i)=>i),Q=l<0?[5,6,7,8,9]:[...Array.from({length:l+1},(_,i)=>i),...Array.from({length:4-l},(_,i)=>5+i)];
  for(const C of [P,Q])for(let j=0;j<5;j++){const u=C[j],v=C[(j+1)%5];if(!edge.some(([a,b])=>a===u&&b===v||a===v&&b===u))edge.push([u,v]);}
  return Array.from({length:N},(_,i)=>edge.filter(([u,v])=>u===i||v===i).map(([u,v])=>u===i?v:u));
 }
 let out=[];
 for(let l of [-1,0,1,2]){
  const G=graph(l),C=Array(11).fill(0),W=Array(11).fill(0);
  for(let s=0;s<G.length;s++)for(const t of G[s]){
   const P=[s,t];
   function dfs(v,prev){
    for(const u of G[v])if(u!==prev){
     const q=P.length;
     if(u===s&&v!==t){W[q]++;if(new Set(P).size===q)C[q]++;}
     if(q<10){P.push(u);dfs(u,v);P.pop();}
    }
   }
   dfs(t,s);
  }
  const excess=W[10]-C[10], expected=W[5]+(l<0?0:l===0?40:20);
  if(excess!==expected||W.slice(1,5).some(Boolean))throw Error([l,C,W]);
  out.push([l,C[10],W[10],excess]);
 }
 return out;
}
transfer(); console.log(intersections());
```
