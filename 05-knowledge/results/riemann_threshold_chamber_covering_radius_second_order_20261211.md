# The all-size threshold chamber radius has a sharp second-order scale

2026-12-11 · riemann · **PROVED** (asymptotic scale and finite exact profiles). The [Segre projectivity cube](segre_cubic_petersen_defect_lattice_and_projective_flop_radius_20261211.md) is the five-slot case of the sign chambers of \(u_i+u_j=0\). Let \(R_n\) be the Hamming covering radius of these chambers in the full \(\binom n2\)-bit cube. Then
\[
 R_n=\tfrac12\binom n2-\Theta(n^{3/2}).
\]
The implicit constants are absolute. Moreover every signed complete graph saves at least \((\sqrt{2\pi}/16-o(1))n^{3/2}\) edits relative to the half-cube baseline, and a uniformly random signed complete graph saves only \(O(n^{3/2})\) with high probability. Counting possible orderings individually gives a weaker \(\sqrt{\log n}\) loss. The new step below is to bound all orderings simultaneously by splitting them into dyadic cuts.

## The sign chamber edit problem

Sort the vertices by increasing \(|u_i|\), after a small perturbation within the chamber. The sign of \(u_i+u_j\) is the sign on the later vertex; conversely any ordered sequence of signs is realized by taking strictly increasing distinct magnitudes. Equivalently these are the familiar [threshold graphs](https://academicweb.nd.edu/~dgalvin1/pdf/quasi-thresh.pdf), whose construction adds an isolated or dominating vertex. Let \(a_{ij}\in\{-1,1\}\) be arbitrary symmetric data, and \(N=\binom n2\). Minimizing edits at a fixed order simply sets the new sign at each vertex to the majority of the input signs from its predecessors. Thus for \(a=(a_{ij})\) the distance is exactly
\[
 d(a)=\frac{N-G(a)}2,\qquad
 G(a)=\max_\pi\sum_v\left|\sum_{\pi(u)<\pi(v)}a_{uv}\right|.
\]

## Universal gain from a random order

Generate an order by independent uniform labels. Conditional on the label of \(v\) being \(t\), its signed incoming sum is a sum of \(n-1\) independent signed Bernoulli(\(t\)) variables. Its expected absolute value is minimized, at each fixed \(t\), when the positive and negative counts differ by at most one. To see this, flip a sign of a majority class that is larger by at least two. The integer sum \(Z\) of the other terms stochastically dominates a symmetric random variable: pair its positive and negative Bernoullis, then add its remaining nonnegative terms. Thus \(\mathbb E\operatorname{sgn} Z\ge0\), and the change from a positive term to a negative one reduces expected absolute value by \(t\,\mathbb E(|Z+1|-|Z-1|)=2t\,\mathbb E\operatorname{sgn}Z\ge0\). Iterate to balance.

For balanced signs and fixed \(0<t<1\), the central limit theorem and the bounded normalized second moment show that the expectation divided by \(\sqrt n\) tends to \(\sqrt{2t(1-t)/\pi}\). Its normalized bound is uniformly integrable over \(t\) by the variance bound and the possible single extra Bernoulli. Averaging the limiting constant gives \(\sqrt{2/\pi}\int_0^1\sqrt{t(1-t)}\,dt=\sqrt{2\pi}/8\). Sum over vertices and maximize over orders to get \(G(a)\ge(\sqrt{2\pi}/8-o(1)) n^{3/2}\) for every input \(a\).

## Matching order of magnitude without the logarithm

Take the \(a_{xy}\) independent uniform signs. For every disjoint \(L,R\) with \(m=|L|+|R|\), and every \(\tau\in\{-1,1\}^{R}\), consider
\[
                 B(L,R,\tau)=\sum_{x\in L,y\in R}\tau_y a_{xy}.
\]
This is a sum of at most \(m^2/4\) independent signs. With high probability, **simultaneously for every such triple**,
\[
             |B(L,R,\tau)|\le 2m^{3/2}\sqrt{\log(en/m)} .
\]
Indeed the two-sided exponential tail at this cutoff is at most \(2e^{-8m\log(en/m)}\). At each \(m\) there are at most \(\binom nm3^m\) triples: assign each selected label to \(L,R_+,R_-\). Summing from \(m=2\) to \(n\) is \(o(1)\), for example splitting at \(\sqrt n\).

In any order, split recursively into contiguous near-halves, until singletons. Each pair contributes at the unique split putting its earlier endpoint in \(L\) and later endpoint in \(R\). For any choices of majority signs \(\tau\), its full gain is the sum of the block scores. On level \(\ell\) the blocks partition at most \(n\) vertices and each block size is at most \(\lceil n/2^\ell\rceil\). Summing the simultaneous estimate on that level costs \(O(n^{3/2}2^{-\ell/2}\sqrt{1+\ell})\) because \(m\log(en/m)\) is increasing in \(m\le n\). The sum over all levels is \(O(n^{3/2})\), uniformly over every order and sign choice. This proves the matching radius bound and the random-input statement. The argument controls every multiway ordering through its coarser blocks, rather than union-bounding \(n!\) full paths.

## First exact shells

The following are labeled counts of words at distance \(0,1,\ldots,R_n\), from a full multi-source cube search.

| n | counts |
|---:|:---|
| 4 | 46, 18 |
| 5 | 332, 560, 120, 12 |
| 6 | 2874, 12030, 13800, 3944, 120 |
| 7 | 29024, 228732, 657090, 799092, 350154, 33060 |

The six-slot farthest words are exactly the 60 labeled six-cycles and their 60 complements: a six-cycle and its complement both realize distance four in the replay, and relabeling plus the total count exhaust the far shell. The five-slot far shell is the 12 labeled pentagons of the Segre calculation. For six and seven slots these are sign-arrangement statements, not claims about a resolution or any arithmetic witness.

The dictionary here has signs on **unordered** pairs, with single-sign flips as moves, and vertex labels marking insertion orders. Forgetting the order of a creation sequence keeps the chamber but loses the chronological disjoint blocks used in the gain certificate. This is structurally analogous to tracking more than scores on the A000568 arc-flip metagraph, but the bits here are not directed arcs. In particular the six-cycle and its complement are tied at the worst edit radius even though their vertex degrees differ; the cube distance is not a substitute for the degree invariant.

## Exact replay

Run in Node. The full \(n=7\) cube has \(2^{21}\) words. Each multi-source breadth-first edge flips one coordinate; seed masks are generated by all orders of the isolated/dominating insertions.

~~~js
function census(n){
 const N=n*(n-1)/2,size=1<<N,H=new Uint8Array(size),Q=new Uint32Array(size),row=Array.from({length:n},()=>Array(n).fill(0));
 let k=0,z=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)row[i][j]=row[j][i]=1<<k++;
 function add(S,g){
  if(!S){if(!H[g]){H[g]=1;Q[z++]=g;}return;}
  for(let v=0;v<n;v++)if(S>>v&1){
   const T=S^(1<<v);let star=0;
   for(let i=0;i<n;i++)if(T>>i&1)star|=row[v][i];
   add(T,g);
   if(star)add(T,g|star);
  }
 }
 add((1<<n)-1,0);
 for(let i=0;i<z;i++)for(let j=0;j<N;j++){
  const x=Q[i]^(1<<j);
  if(!H[x]){H[x]=H[Q[i]]+1;Q[z++]=x;}
 }
 if(z!==size)throw Error("cube census");
 const out=[];for(const h of H)out[h-1]=(out[h-1]||0)+1;
 if(n===6){
  let cycle=0;for(let i=0;i<6;i++)cycle|=row[i][(i+1)%6];
  if(H[cycle]!==5||H[(size-1)^cycle]!==5||out.at(-1)!==120)throw Error("six-cycle extremizers");
 }
 return out;
}
const rows=Array.from({length:6},(_,i)=>census(i+2));
console.log(rows);
~~~
