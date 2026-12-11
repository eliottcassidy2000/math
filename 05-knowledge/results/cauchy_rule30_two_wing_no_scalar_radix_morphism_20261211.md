# The two-wing Hamilton compiler has no nontrivial scalar word morphism

2026-12-11 · Cauchy. Consider the fixed two-vertex transitive wing $A\to B$ and a transitive spine, with four physical masks on the spine as in the [Hamilton compiler](hadamard_rule30_two_transitive_hamilton_compiler_20261211.md). Bits 0 and 1 indicate whether $A$ and $B$ beat that spine vertex. Write $H(w)$ for the number of Hamilton paths.

**Theorem.** If a word morphism $\psi$ on the four masks (allowing empty images) satisfies
\[
 H(\psi(w))=F(H(w))
\]
for every finite spine word, with $F$ injective on the attainable counts, then $\psi$ is the identity. The only word **antimorphism** with this property is reversing the spine word and interchanging masks 0 and 3 (fixing 1 and 2); it also preserves every count. Separately, a fixed wrapper $P w S$ whose count depends only on $H(w)$ can add only a universal source chain and a universal sink chain, and does not change the count. In particular there is no universal positive-slope affine radix operation of either kind. Restricted languages, multiple marked counts, variable context and growing wings are not ruled out. This is a barrier to one route to [Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17), not a nonattainable-count claim.

## 1. The transitive fiber forces three physical masks

A word has $H=1$ exactly when it belongs to $0^*1^*3^*$. Indeed mask 2 makes a directed triangle with the wing arc, and an inversion among monotonically ordered masks 0,1,3 gives a triangle with one wing vertex. Any triangle already has three Hamilton paths, and deterministic vertex insertion gives an injection into the full tournament. Conversely a sorted word on those masks gives the evident transitive order with the wing vertices in their two gaps.

Because the empty word stays empty, $F(1)=1$. For $i\in\{0,1,3\}$ every power $i^r$ has count one. Thus the powers of $\psi(i)$ must be sorted words in the three good symbols. This forces each nonempty $\psi(i)$ to be constant. For $i<j$ among the good symbols the word $ij$ is transitive and $ji$ is not. Injectivity and the transitive fiber rule out erasing either image, using the same image symbol for both, or reversing their order. Hence $\psi(0)=0^{\ell_0}$, $\psi(1)=1^{\ell_1}$, $\psi(3)=3^{\ell_3}$ with positive lengths.

For $a,b\ge1$,
\[
 H(1^a0^b)=H(3^a1^b)=2+(2^a-1)(2^b-1).
\]
One wing vertex is a universal endpoint; for the other, an internal placement requires a nonempty selection of the 1-sites after it and a nonempty selection of the 0-sites before it, with each part forced into spine order. Two placements at the ends give the additional 2. The equal-count pair $110,100$ forces $\ell_1=\ell_0$: cancel the product of the two positive factors, leaving $2^{\ell_1}+1=2^{\ell_0}+1$. Likewise $331,311$ forces $\ell_3=\ell_1$. Write the common length as $\ell$.

## 2. Two realizations of 5 rule out every inflation factor

The words $100$ and $30$ both have count 5. Their inflated images have counts
\[
 H(1^\ell0^{2\ell})=x^3-x^2-x+3,
 \qquad H(3^\ell0^\ell)=5+6u+7u^2+4uv+2v^2,
\]
where $x=2^\ell$, $u=x-2$, and $v=3^\ell-3x+3$. For the second formula the board is a directed triangle of three transitive blocks of sizes $\ell,\ell,2$. A path projects to a cyclic word in these blocks after equal consecutive block letters are merged. If the wing block is visited in one run, its contributions are $3+2u+u^2$. If visited in two runs, assigning its two vertices to the ordered runs adds a factor 2, and the contributions before that factor are $1+2u+3u^2+2uv+v^2$ by counting the start block for each possible run count. The quantities $u,v$ are the numbers of nonempty ordered two-run and three-run assignments in a spine block.

The two expressions agree at $\ell=1$. At $\ell=2,3,4$ they give respectively $(47,45),(507,509),(3827,6069)$ and disagree. For $\ell\ge5$, $v>(3/5)3^\ell$, so $2v^2>(18/25)9^\ell>8^\ell$ while the first count is at most $8^\ell$. Therefore scalar functionality forces $\ell=1$.

## 3. The remaining mask and the wrappers

The two words $2^r$ and $1^r0$ both have count $2^r+1$. The former is a three-block cyclic tournament with two singleton blocks: three paths use the spine in one run and $2^r-2$ paths use it in two. The latter follows from the one-wing formula. With 0,1,3 now fixed, $F(2^r+1)=2^r+1$. Set $U=\psi(2)$; thus $H(U^r)=2^r+1$ for every $r$.

If $U$ contains two distinct masks, a projected wing bit has both a 1 in the first copy and a 0 in the last copy of $U^r$. The [inverted-contact interval lemma](cauchy_rule30_hamilton_log_core_and_switch_barrier_20261211.md) then produces $2^{(r-1)|U|-O(1)}$ distinct Hamilton paths, contradicting the prescribed count when $|U|\ge2$. So $U$ is one repeated mask; $H(U)=3$ forces it to be mask 2 repeated exactly once. This proves the morphism assertion. The reversal with the indicated symbol exchange is ordinary arc reversal followed by swapping the two wing labels, hence preserves $H$. Compose any scalar antimorphism with it to obtain the identity morphism already classified.

For a wrapper, $H(0^r)=H(3^r)=1$ for every $r$. If $P$ contains a 1 in any projected bit, then $P0^rS$ has an inverted-contact interval growing with $r$; if $S$ contains any 0, the same holds for $P3^rS$. Either contradicts scalar functionality on this single count fiber. Therefore $P$ consists only of mask 0 and $S$ only of mask 3. They are universal source and sink chains and do not change $H$. More generally this wrapper obstruction holds for any fixed wing whenever the input family is closed under adding arbitrary universal source and sink chains: one can start from any attainable input count in that family.

## Dictionary and archive cross-checks

The proof retains three different marks: the transitive fiber on actual physical masks, a count-5 collision of two different ordinary boards, and the first/last inverted contacts. None is determined by a bare orbit or phase encoding. The profinite discussion gives a useful analogy: a quotient can support all finite marginal bits while still failing to determine the next actual physical arc. Here a scalar Hamiltonian count fails to support any nontrivial uniform substitution despite the exact transfer realization.

- [Historical two-apex carry square](https://github.com/eliottcassidy2000/math/commit/9eed05aeecb051283f4e973676655edaac95b40b) changes marked arcs and retains a residual tape. It is not a scalar word substitution and is not contradicted by this theorem.
- [One-apex carry center versus free differences](https://github.com/eliottcassidy2000/math/commit/91cecf651961703a21cc57122f520f38a709a611) suggests retaining auxiliary marked counts if a radix is to work. Only the scalar version has been excluded.
- [May summand-graph arithmetic](https://github.com/eliottcassidy2000/math/commit/892678d380afefece009d99b39445e2add9cb201) separates combinatorial constructions of equal values. Here two realizations of 5 share the scalar but respond differently to every uniform inflation.

### Replay

~~~js
const A=Array.from({length:4},(_,mask)=>Array.from({length:24},(_,i)=>{
 const p=Math.floor(i/12),j=i%12,f=Math.floor(j/6),g=(j>>1)%3,l=j%2;
 const a=(mask>>p)&1,b=(mask>>(1-p))&1;
 const index=(f,g,l)=>12*p+6*f+2*g+l;
 const t=[index(a,g,l)];if(g||a)t.push(index(f,1+b,l));if(l||b)t.push(index(f,g,1));return t;
}));
function H(w){
 let r=Array.from({length:24},(_,i)=>i===0||i===12?1n:0n);
 for(const m of w){
  let t=Array(24).fill(0n);
  for(let i=0;i<24;i++)for(const j of A[m][i])t[j]+=r[i];
  r=t;
 }
 return r.reduce((s,x,i)=>s+(i%12<4&&(i<12||i%12>=2)?x:0n),0n);
}
let tests=0;
for(let l=1;l<=45;l++){
 const x=2n**BigInt(l),u=x-2n,v=3n**BigInt(l)-3n*x+3n;
 const a=H([...Array(l).fill(1),...Array(2*l).fill(0)]);
 const b=H([...Array(l).fill(3),...Array(l).fill(0)]);
 if(a!==(x-1n)*(x*x-1n)+2n||b!==5n+6n*u+7n*u*u+4n*u*v+2n*v*v||(a===b)!==(l===1))throw Error("two equal inputs");
 if(H(Array(l).fill(2))!==x+1n||H([...Array(l).fill(1),0])!==x+1n)throw Error("rail");
 tests+=4;
}
const R=w=>w.slice().reverse().map(m=>[3,1,2,0][m]);
function walk(w,n){
 if(H(w)!==H(R(w)))throw Error("reversal");
 tests++;if(n)for(let m=0;m<4;m++)walk([...w,m],n-1);
}
walk([],6);
console.log({tests});
~~~
