# The first actual odd-trace obstruction among bounded balanced edits

**PROVED.** For clean length ℓ=2m+1 the strict alternating extremum holds whenever n≥cot²(π/(ℓ−1)). Beyond this mean-only bound, among all score-preserving edits that flip a bounded number of arcs of a doubly regular board, the earliest offset at which the clean alternation can fail is exactly

    a₀ = π√3 coth(π√3/2) ≈ 5.488763

above ℓ=π√n. At leading order the minimizers are precisely disjoint directed 3- and 6-cycles of flipped arcs. Thus no bounded edit, including partial edit patterns outside induced-block reversal, improves the single triangle's offset. This does not decide what growing edit supports or unrelated competitors do in the gap between offsets 1 and a₀.

## One more unit in the global supporting-line bound

Use the [clean trace normalization](ramanujan_tournament_clean_odd_trace_sharp_pi_threshold_20261211.md)

    f(x)=(1+x)^(m+1/2) sin((2m+1) arctan(1/√x)).

Set α=arctan(1/√x); direct differentiation gives

    f′(x)=(m+1/2)(1+x)^m sin(2mα)/√x.

Its m−1 distinct positive roots are x_j=cot²(jπ/(2m)), 1≤j≤m−1. At each, f(x_j)=(-1)^j(1+x_j)^m. Since the extreme magnitudes decrease with j, while f(0)=±1 and f tends to positive infinity, f has its unique global minimum at x₁. Also f′ is a polynomial of positive leading coefficient with exactly these roots. Its product of nonnegative linear factors is strictly increasing above x₁, so f is strictly convex there. For n≥x₁ the tangent at n lies below f on [x₁,∞), and to the left it lies below f(x₁), since its slope is nonnegative. This improves the [parallel largest-root bound](heraclitus_tournament_odd_trace_cotangent_threshold_20261211.md) by using the largest *critical point*, roughly one extra unit in ℓ at scale √n. Summation over the squared skew spectrum proves the strict regular-tournament comparison.

## The finite edit matrix determines the leading offset

Let D be a doubly regular skew adjacency, and let F be the signed skew matrix on the flipped arcs only, with entries in {0,±1} and signs taken from D before editing. The new matrix is D−2F. Score preservation is F1=0. Keep the number of flipped arcs bounded as n tends to infinity, so the active matrices F range over finitely many possibilities up to relabeling. This permits more than [reversing a regular induced block](fermat_doubly_regular_induced_reversal_spectral_transform_20261211.md).

In the constant complement split W=im F, W⊥. Let K and H be the diagonal and upper off-diagonal blocks of D touching W, and pad the restriction of F by zero off W. Since D²=−nI there, HHᵀ=nI+K². The centered new squared skew matrix is

    2(DF+FD)−4F² = [ O(1)     2FH ]
                   [ (2FH)ᵀ    0  ].

The diagonal block has uniformly bounded norm because every vector in W is supported on the bounded active set. The upper off-diagonal block divided by √n has singular values 2√t+O(1/n), where t runs over the positive eigenvalues of −F² counted with multiplicity, since HHᵀ/n=I+O(1/n). The symmetric off-diagonal matrix has eigenvalues in plus/minus singular-value pairs, and adding the bounded diagonal block changes each by O(1) by the min-max principle. All but at most twice rank(F) values are exactly unchanged. Consequently the differing squared ambient values are n±2√(nt)+O(1).

At ℓ=π√n+a with bounded a, use H_n=(1+n)^(ℓ/2). For each nonzero t put b_t=π√t. The phase of the two altered values is π+(a∓b_t)/√n+O(n^−1), while their amplitudes divided by H_n tend to exp(±b_t). The signed trace difference off the constant line, with the common 2^−ℓ omitted and multiplied by √n/H_n, is therefore

    2 Σ_t [ b_t sinh(b_t) − a(cosh(b_t)−1) ] + o(1).

It is positive for a below a_F=Σ b_t sinh(b_t)/Σ(cosh(b_t)−1) by a fixed gap, and negative above; errors are uniform for bounded edit size and bounded a. This is only the leading boundary and makes no sign claim at exact equality.

## Why no bounded edit beats a triangle

Put G=−F²=FFᵀ. Its diagonal is the degree d_i in the undirected flipped support, and each row sums to zero. Every nonisolated vertex has even degree at least two by signed balance. Since G has integer entries, Σ_(j≠i)G_ij²≥|Σ_(j≠i)G_ij|=d_i. Consequently, for M_j=Σ_t t^j,

    M₂ = tr(G²) ≥ Σ_i (d_i²+d_i) ≥ 3 tr(G)=3 M₁.

By log-convexity of the positive power sums (Cauchy–Schwarz), M_j/M₂≥3^(j−2) for j≥3 and M₁/M₂≤1/3. Let g(t)=π√t sinh(π√t)−a₀(cosh(π√t)−1). Its t^j coefficient is (2j−a₀)π^(2j)/(2j)!, negative at j=1,2 and positive for j≥3. Apply the moment bounds term by term, reversing the direction for the first coefficient:

    Σ_t g(t)/M₂ ≥ g(3)/9 = 0.

Thus a_F≥a₀. Equality forces both M₂=3M₁ and equality in the moment log-convexity step M₃ M₁≥M₂², so every positive t equals 3 and each active vertex has degree two. Signed balance makes each component a directed cycle. A cyclic shift gives its squared magnitudes as 4sin²(2πj/L) for cycle length L; all nonzero values are 3 exactly when L=3 or 6. Conversely either cycle type has precisely that positive spectrum and hence reaches a₀. The equality is a classification of the flipped-support pattern when it occurs, not a claim that every such pattern embeds in every host.

## Archive and replay

The [March Hamming-shell fit](https://github.com/eliottcassidy2000/math/commit/3c95d4b498de88f482e8859fc02b6cd557dc08c3) is a warning that equal flip counts do not identify the relevant spectral statistic. Reread the signed conference characterization and its interlacing step in [Boussaïri et al., §4, Lemma 4.2](https://journals.uwyo.edu/index.php/ela/article/download/6407/5755/11309#page=6), cited by the induced-block result. The new comparison uses the flat ambient skew square only as the baseline, and the balance of the signed edit for the power-sum inequality. It does not follow from order or Hamming distance alone.

Exact finite control of the moment and equality criteria on 8,072 nonzero balanced ternary skew supports of sizes 3 through 6, including 230 equality controls. Spectral perturbation and the large-n asymptotic are proved above, not inferred from the census.

~~~js
let cases=0,extremizers=0;
for(let n=3;n<=6;n++){
 const F=Array.from({length:n},()=>Array(n).fill(0)), row=Array(n).fill(0);
 const jn=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)jn.push([i,j]);
 function check(){
  const G=F.map((a,i)=>F.map(b=>a.reduce((s,x,k)=>s+x*b[k],0)));
  let M1=0,M2=0,M3=0;
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){
   if(i===j)M1+=G[i][i];M2+=G[i][j]**2;
   for(let k=0;k<n;k++)M3+=G[i][j]*G[j][k]*G[k][i];
  }
  if(M1===0)return;
  cases++;
  if(M2<3*M1 || M3*M1<M2*M2)throw Error("moment");
  const seen=new Set();let onlyShortCycles=true;
  for(let i=0;i<n;i++)if(G[i][i]&&!seen.has(i)){
   const S=[i];seen.add(i);
   for(const a of S)for(let j=0;j<n;j++)if(F[a][j]&&!seen.has(j)){seen.add(j);S.push(j);}
   if((S.length!==3 && S.length!==6)||S.some(a=>G[a][a]!==2))onlyShortCycles=false;
  }
  if((M2===3*M1&&M3===9*M1)!==onlyShortCycles)throw Error("equality");
  if(onlyShortCycles)extremizers++;
 }
 function go(t){
  if(t===jn.length){if(row.every(x=>x===0))check();return;}
  const [i,j]=jn[t];
  for(let s=-1;s<=1;s++){
   F[i][j]=s;F[j][i]=-s;row[i]+=s;row[j]-=s;
   if(j<n-1||row[i]===0)go(t+1);
   row[i]-=s;row[j]+=s;
  }
 }
 go(0);
}
console.log({cases,extremizers});
~~~
