# Seven-cycle support defect: exact Walsh census and long-length residual decay

On a named ℓ-set let c_ℓ count directed Hamiltonian cycles (rotation removed) and D_ℓ=(c_ℓ−1)_+. Camion's theorem gives D_ℓ=c_ℓ−1_strong. Orient each edge independently with fair signs X_ij=+1 for i→j when i<j. For a fixed named support G write w_G=E[D_ℓ∏_{ij∈G}X_ij].

## Exact seven-site census
The local mean is 632437/131072. For each named v-set, let A_v be the sum of squared coefficients with active support exactly that set. All labeled v-sets have the same mass. Exact values:
```
v          3           4          5           6           7
2^34 A_v   6249302643  210675     1002503370  5898870930  10655087877
```
(The pooled transform masses are divided by binom(7,v) and 2^42.) On N labeled vertices,
Var Σ_{|S|=7} D_7(T[S]) = Σ_{v=3}^7 binom(N,v)binom(N−v,7−v)^2 A_v.
Indeed each monomial has the same coefficient for every containing named 7-set, and distinct monomials are orthogonal. The outgoing wedge coefficient is −45641/131072. The square with edges 02,03,12,13 has coefficient −265/131072. Thus the score (wedge) projection explains 1−(280900/2083100881)/N+O(N^−2) of the variance. The disjoint-wedge grade has active support six and enters at relative order N^−3, rather than as the leading four-site residual.

## General length: SCC recurrence gives the square coefficient
For fixed odd ℓ≥5, the Hamilton-cycle coefficient of an outgoing wedge is −2^{1−ℓ}(ℓ−3)!: count the two forced directed chain orders through the center. The square coefficient of c_ℓ vanishes, because a full directed cycle cannot contain a proper entire smaller unoriented cycle as edge subset.

Let W_G(k)=E[1_strong∏_{e∈G}X_e] for a named graph G and k vertices including all unmarked labels. For G nonempty enumerate the unique first SCC S of a nonstrong tournament:
W_G(k)=−Σ_{∅≠S⊊V, complement S independent in G} 2^{−|S|(k−|S|)} χ_G(cross signs) W_{G[S]}(|S|).
For G empty replace the left-hand expression by 1 minus the corresponding positive sum. The complement is unrestricted; if it contains a marked edge, its expectation is zero. Cross signs are fixed from S to complement; hence this is an exact recurrence, with empty/full small base boards handled directly.

For the wedge, singleton first component at center and singleton complement at center give −2^{2−k} plus O(poly(k)2^−2k), since P(nonstrong)≤Σ_{s=1}^{k−1}binom(k,s)2^−s(k−s)=O(k2^−k). Other possible singleton complements either leave a single edge (converse forces zero) or leave the wedge on k−1 vertices, with W bounded by P(nonstrong). Other cuts cost O(poly(k)2^−2k). So W_wedge(k)=−2^{2−k}+O(poly(k)2^−2k).

For the oriented K2,2 lex square (all four signs reference the same bipartition direction), the four singleton marked complements leave signed wedges with the appropriate product of crossing signs, giving +2^{6−2k}+O(poly(k)2^−3k). The two same-side pair complements give −2^{5−2k}+O(poly(k)2^−3k). A source singleton cannot cover all edges; a source pair that covers all marked edges is not a strong two-vertex tournament. Cuts with both sides at least three cost O(poly(k)2^−3k). A complement of one marked and one unmarked vertex leaves a wedge and is similarly suppressed. The remaining terms from unmarked singletons and pairs involve W_square(k−1), W_square(k−2) with factors at most (k−4)2^{1−k}, binom(k−4,2)2^{−2(k−2)}. First induct on k to obtain |W_square(k)|=O(2^−2k): the known inhomogeneous sum is O(2^−2k) and after scaling the recursive factors tend to zero. Now substitute this bound back to get
W_square(k)=2^{5−2k}+O(poly(k)2^−3k).

Consequently
w_wedge=−2^{1−k}(k−3)!+2^{2−k}+O(poly(k)2^−2k),
w_square=−2^{5−2k}+O(poly(k)2^−3k).
At active vertices three only wedges survive; at four, only the square survives: converse kills odd degree, and sign-changing relabelings kill disjoint edges, pendant-triangle and K4. There are three wedge monomials on three vertices and three square monomials on four vertices. For fixed ℓ the relative score residual is
[(ℓ−3)²/4] (w_square/w_wedge)^2/N + O_ℓ(N^−2).
As ℓ→∞ the coefficient tends in ratio to 2^{6−2ℓ}/((ℓ−4)!)². This is the fixed-ℓ first coefficient, not a uniform assertion when ℓ grows; five-site path contributions can compete in that regime. See the independent [growing-length transition](https://github.com/eliottcassidy2000/math/commit/7a474b205dbcc7a5f3180f787811d00157d1c7d4), and [exact SCC coefficients through nine](https://github.com/eliottcassidy2000/math/commit/021ecd277969cbcb20bd261f84b926e16a8a3e31).

## Exact replay
Plant all (ℓ−1)! anchored directed cycles, enumerate their compatible boards and add counts. Integer Walsh transform of max(0,count−1) gives unnormalized coefficients; all transform integers below 2^53, squared mass accumulated as BigInt. Replay five and seven:
```javascript
function calc(n){let E=[],ix=Array.from({length:n},()=>Array(n));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){ix[i][j]=ix[j][i]=E.length;E.push([i,j])}let M=1<<E.length,full=M-1,C=new Uint16Array(M),p=Array.from({length:n-1},(_,i)=>i+1),nc=0;function perm(a){if(a===p.length){let w=0,b=0,seq=[0,...p,0];for(let i=0;i<n;i++){let x=seq[i],y=seq[i+1],k=ix[x][y];w|=1<<k;if(x<y)b|=1<<k}let f=full^w;for(let v=f;;v=(v-1)&f){C[b|v]++;if(!v)break}nc++;return}for(let i=a;i<p.length;i++){[p[i],p[a]]=[p[a],p[i]];perm(a+1);[p[i],p[a]]=[p[a],p[i]]}}perm(0);let W=Float64Array.from(C,v=>Math.max(0,v-1));for(let h=1;h<M;h*=2)for(let i=0;i<M;i+=2*h)for(let j=i;j<i+h;j++){let a=W[j],b=W[j+h];W[j]=a+b;W[j+h]=a-b}
let by={},byVD={},sample={},pc=new Uint8Array(M),vs=new Uint8Array(M);for(let i=1;i<M;i++){let b=i&-i,k=31-Math.clz32(b);pc[i]=pc[i^b]+1;vs[i]=vs[i^b]|(1<<E[k][0])|(1<<E[k][1]);if(!W[i])continue;let v=vs[i].toString(2).replace(/0/g,"").length,d=pc[i],s=BigInt(W[i]);by[v]=(by[v]||0n)+s*s;let k2=v+":"+d;byVD[k2]=(byVD[k2]||0n)+s*s;sample[k2]??={mask:i,coef:W[i],edges:E.filter((_,j)=>i>>j&1)}}return {n,nc,meanNum:W[0],den:M,by:Object.fromEntries(Object.entries(by).map(([a,b])=>[a,b.toString()])),byVD:Object.fromEntries(Object.entries(byVD).map(([a,b])=>[a,b.toString()])),sample}}
for(let n of [5,7]){let x=calc(n);console.log(x)}

```

## Archive bridges
[Five-cycle support error](https://github.com/eliottcassidy2000/each-problem/commit/2759246be52cd6b75a2a67151d0e43518afe4c04) and [odd cycle Walsh support law](https://github.com/eliottcassidy2000/each-problem/commit/baf09485263ee83e52357e975a968ee9ed05197c) supply distinction between multiplicity and support. [Walsh forest condensation](https://github.com/eliottcassidy2000/math/blob/69348cfee340591a5e0c1dfc9a14dfa448c1d635/research/nemenyi-high-walsh-forest-condensation-asymptotic.md) explains why shape, not only degree, survives projection. [Score-independent fixed-length Gaussian residual](https://github.com/eliottcassidy2000/each-problem/commit/34af60dd062d89dcdb7c6313fec1a16d2f6b7bce) concerns joint limiting projection, not a CLT conditional on every score vector.
