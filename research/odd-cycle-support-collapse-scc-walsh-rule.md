# All-length Walsh correction for odd-cycle support collapse

In a uniform tournament on a named \(\ell\)-set, \(\ell\) odd and at least 5, let \(D=(c_\ell-1)_+\), where \(c_\ell\) counts **actual** directed Hamilton cycles once each. Camion's theorem gives \(D=c_\ell-\mathbf1_{\rm strong}\). Write \(w_\ell\) for the Fourier coefficient of an outgoing wedge and \(s_\ell\) for the Fourier coefficient of a directed-around-the-square product \(S_{01}S_{12}S_{23}S_{30}\), with \(S_{ij}=+1\) for \(i\to j\) and \(S_{ji}=-S_{ij}\).

The named SCC calculation below gives exact values without enumerating whole tournaments. It gives \(w_5=-3/64\), \(s_5=-1/32\), \(w_7=-45641/131072\), \(s_7=-265/131072\), agreeing with the finite five- and seven-site Walsh reports (the latter square uses lex signs, opposite to the cyclic product here). As \(\ell\to\infty\),
\[
 w_\ell=-2^{1-\ell}(\ell-3)!+2^{2-\ell}+O(\ell^2\,2^{-2\ell}),\qquad
 s_\ell=-2^{5-2\ell}+O(\ell^3\,2^{-3\ell}).
\]
For each fixed \(\ell\) with \(w_\ell\ne0\), the fraction of variance of the summed support defect on N sites explained by degree-two score projection is
\[
 1-\frac{(\ell-3)^2}{4N}(s_\ell/w_\ell)^2+O_\ell(N^{-2}).
\]
Thus its inverse-N loss coefficient decays as \((\ell-3)^2\,2^{6-2\ell}/((\ell-3)!)^2\) in the subsequent large-\(\ell\) limit. No uniform-in-\(\ell,N\) claim is implied.

## Ordered components before taking moments

For an ordered partition into k nonempty blocks, impose all cross arcs from an earlier block to a later block. On a fixed tournament with r strong components, such a partition is exactly a consecutive coarsening of its ordered SCC list. Summing the cross-arc indicators with weight \((-1)^{k-1}\) therefore gives the strong indicator, by \((1-1)^{r-1}\).

Against a marked arc product, a term has zero expectation unless every marked arc crosses blocks. Otherwise the expectation is the product of its imposed signs, times \(2^{-\#\text{cross arcs}}\) and the alternating partition weight. This identity applies to every named arc product. For exact arithmetic it is quicker to split off the unique initial strong component: strict nonempty initial subsets contribute their strong weighted sum times the unrestricted weighted sum of the complement, with the cross signs forced. The unrestricted sum is zero if it still contains any marked arc. Only the marked subset and the number of unmarked vertices are needed for the recurrence.

For the wedge, the largest block can have size \(\ell-1\) only if the remaining vertex is the center. Its two positions have strong weight minus and mark sign plus. All other contributions together are \(O(\ell^2 2^{-2\ell})\). The cycle term itself contributes \(-2^{1-\ell}(\ell-3)!\): each orientation of the forced two-edge path has \((\ell-3)!\) Hamilton completions and wedge sign minus.

For the square, the largest block can have size \(\ell-2\) but no larger: the outside pair must cover the square, so it is one of its two diagonals. For each diagonal, there are two ordered partitions with the pair in one block (sign minus), and six ordered partitions with two singleton blocks (sign plus, one additional constrained arc). The cyclic mark sign is plus throughout because each removed vertex accounts for one incoming and one outgoing edge. The strong indicator's leading weight is therefore \(2(-2+6/2)2^{-2(\ell-2)}\). The count of Hamilton cycles contributes zero to this coefficient, since an undirected four-cycle cannot be contained in their spanning cycle. The first remaining block-size tail is \(O(\ell^3 2^{-3\ell})\).

For the tail estimates, a unique block of size \(\ell-k>\ell/2\) costs \(2^{-k(\ell-k)}\) in cross edges and has \(\binom{\ell}{k}\) choices. On the remaining k sites the expected number of ordered admissible partitions is at most \(2^{k-1}\) (coarsen their actual SCC list), with at most k+1 placements of the large block. The sum for \(k\ge j\) is \(O(\ell^j 2^{-j\ell})\) for fixed j=2,3: to \(\ell/4\) the successive bounds decrease geometrically for large \(\ell\), and between \(\ell/4\) and \(\ell/2\) the quadratic exponent dominates. If no block exceeds \(\ell/2\), there are at least \(\ell^2/4\) cross edges; bounding the number of ordered partitions by \(\ell!2^{\ell-1}\) makes this contribution negligible as well.

## Why the square is the first score-invisible mode

Converse invariance kills odd edge degrees. On three active sites the wedge is the only candidate; its sum is a centered squared-score statistic. On four active sites, two disjoint edges, the paw (triangle with a pendant edge), and the six-edge complete graph each have a vertex relabeling that negates the monomial, so their coefficients vanish. The only remaining type is the four-cycle. There are three wedges on each three-set and three squares on each four-set. Each named coefficient on v sites lifts from the \(\ell\)-set sum by \(\binom{N-v}{\ell-v}\); orthogonality then gives the ratio above, with all supports v≥5 contributing at relative order at most \(N^{-2}\).

## Exact replay

The following returns each rational as numerator and exponent of two in the denominator. The last column compares the cyclic-sign square to the magnitude of its leading asymptotic.

```js
function sccWalsh(n,verts,edges){
 const pop=m=>{let k=0;for(;m;m&=m-1)k++;return k;},memo=new Map();
 const tot=(q,s)=>edges.some(([i,j])=>(s>>i&1)&&(s>>j&1))?0n:1n<<BigInt((q+pop(s))*(q+pop(s)-1)/2);
 function f(q,s){const key=q*16+s;if(memo.has(key))return memo.get(key);
 let r=tot(q,s);
 for(let a=s;;a=(a-1)&s){const b=s^a;let sign=1n;for(const [i,j] of edges)if((b>>i&1)&&(a>>j&1))sign=-sign;
 for(let k=0,c=1n;k<=q;k++){
 if((a||k)&&(b||q-k)){const t=tot(q-k,b);if(t)r-=c*sign*f(k,a)*t;}
 c=c*BigInt(q-k)/BigInt(k+1);
 }
 if(!a)break;
 }
 memo.set(key,r);return r;
 }return f(n-verts,(1<<verts)-1);
}
const fact=n=>{let x=1n;for(let i=2;i<=n;i++)x*=BigInt(i);return x;};
function defect(n){
const N=BigInt(n*(n-1)/2),w=-2n*fact(n-3)*(1n<<(N-BigInt(n)))-sccWalsh(n,3,[[0,1],[0,2]]);
const c=-sccWalsh(n,4,[[0,1],[1,2],[2,3],[3,0]]);
function reduce(a){let d=N;while(a&&!(a&1n)){a>>=1n;d--;}return [String(a),String(d)];}
return [n,reduce(w),reduce(c),Number(c)/2**Number(N-2n*BigInt(n)+5n)];}
for(let n=5;n<=19;n+=2)console.log(defect(n));
```

Archive lenses: [ordered-component deck commutator](https://github.com/eliottcassidy2000/math/blob/69348cfee340591a5e0c1dfc9a14dfa448c1d635/research/tournament-deck-logarithmic-blindness-commutator.md) keeps the SCC order; [sevenfold reachability topology](https://github.com/eliottcassidy2000/math/blob/69348cfee340591a5e0c1dfc9a14dfa448c1d635/research/chan-pak-sevenfold-topology.md) distinguishes ordered coarsening from a mere partition; [literal two-switch atom](https://github.com/eliottcassidy2000/math/blob/69348cfee340591a5e0c1dfc9a14dfa448c1d635/05-knowledge/results/live_exterior_reader_20261116/ANALOGIES.md) shows how an unmarked count can miss a named contact. The [five-cycle support-collapse proof](https://github.com/eliottcassidy2000/each-problem/commit/2759246be52cd6b75a2a67151d0e43518afe4c04) supplies the first finite comparison. This is a graph-statistics result, not a Hamilton extremality or attainable-count result.
