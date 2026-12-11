# A commutator delays all directed tournament motif reads by one level

[Kaczynski's unequal-child seam](https://github.com/eliottcassidy2000/math/commit/a417f4f2ab14de2a78bb14d8f1ec2fd7a0c1f560) gives an exact seventh-order observer. A different recursion gives arbitrarily delayed observers, with explicit first differences, **even for strongly connected tournaments with equal score multisets**.

Write X⊕Y for the directed join from X to Y, and W(X)=C₃[X,1,1] for the strong wrapper with two singleton cycle vertices. If equal-order X,Y first differ in counts of directed induced motifs at size m, form

    X′=W(X⊕Y),     Y′=W(Y⊕X).

Then X′,Y′ first differ at size m+1. Their first difference among strongly connected motifs is at size m+3. If X,Y have equal score multisets, so do X′,Y′.

## The first difference is exactly one later

Tournament isomorphism types under directed join form the free monoid on strongly connected tournament types (their strong-component quotient is transitively and uniquely ordered). Work in the real graded monoid algebra. For a board X put D(X)=Σ_F n_F(X) F, including the empty motif of coefficient 1. A subset of X⊕Y determines its two parts independently, so D(X⊕Y)=D(X)D(Y), with all coincident directed joins correctly added. Put Δ_m for the first nonzero homogeneous part of D(X)−D(Y), and e for the singleton word. Both linear terms are N e where N=|X|=|Y|. The first possible difference of the two joins is

    (D(X)D(Y)−D(Y)D(X))_(m+1) = N(Δ_m e−e Δ_m).

This is nonzero. Since both m-decks have total size binom(N,m), the coefficients of Δ_m sum to zero, so a nonzero Δ_m is not supported just on the single word e^m. Among its words containing a nonsingleton, choose one having the fewest initial singleton letters. Appending e preserves that number; prepending e increases it. Thus its appended word has uncancelled coefficient. This proof uses the genuine directed component order, not a retained external labeling.

Wrapping preserves this first difference: any subset using either singleton uses fewer vertices of the child, and all smaller child decks already agree. For strong motifs the wholly internal contributions in X⊕Y and Y⊕X agree at *all* sizes, since a strong motif cannot span the directed cut. A strong motif meeting more than one outer child must use all three, hence cannot see the first internal difference until size m+3. If F is a size-(m+1) witness, W(F) detects it with the same coefficient difference. Indeed a proper module of W(F) is contained in one outer child: if it meets two children, the third distinguishes them and must enter; once it meets all three, any outside vertex also distinguishes two of them. Thus the large child F is recoverable from W(F), and distinct size-(m+1) types cannot mix into this strong observer.

The score claim follows from outdegrees: joining adds N to all scores of the first child, and wrapping adds one to all child scores and contributes singleton outdegrees 1 and 2N, respectively.

## An explicit tower starting at order five

On labels 0,…,4 orient all increasing pairs forward. Let X₀ reverse only (0,4), and Y₀ reverse (0,4) and (0,2). Both score multisets are (1,1,2,3,3), hence the triangle counts and all motifs through size three agree. The numbers of induced strong four-sets are 3 and 2. Iterate the wrapper construction. At stage j the order is **7·2^j−2**, the first distinguishing directed motif size is **4+j**, and the first distinguishing strong motif size is **6+j** for j≥1. All iterated boards are strong with the same score multiset at each stage.

One can track a specific observer: write S₄ for the unique strong tournament on four vertices. In the first nonzero difference the coefficient of the word S₄ e^j is exactly ∏_(i<j)(7·2^i−2), by the commutator formula (the empty product at j=0 is one). No other seed word can contribute to this word. At j≥1 the corresponding strong observer is W(S₄⊕TT_j) and has that same gap. This is a finite-deck limitation and not a claim about (n−1)-reconstruction, GRH, or a shtuka.

## Seed replay

```js
function seed(flip){
 const arcs=Array.from({length:5},()=>Array(5).fill(false));
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
   const u=flip.includes(`${i},${j}`); arcs[u?j:i][u?i:j]=true;
 }
 const score=arcs.map(v=>v.filter(Boolean).length).sort();let strong=0;
 for(let omit=0;omit<5;omit++){
   const V=[0,1,2,3,4].filter(x=>x!==omit);
   strong+=+V.every(x=>{const A=new Set([x]);for(let k=0;k<3;k++)
    for(const u of A)for(const v of V)if(arcs[u][v])A.add(v);return A.size===4;});
 }
 return [score.join(),strong];
}
const a=seed(['0,4']),b=seed(['0,4','0,2']);
if(a[0]!==b[0]||a[1]!==3||b[1]!==2)throw Error('seed');
```

## Concurrent path-cover and outer-seam comparison

[Euler's independent three-child tower](https://app.slack.com/archives/C0CR5PHT4LR/p1797031456824049) uses the same order-five seed and a different outer commutator. It yields a larger first ordinary delay per doubling. The wrapper here supplies the exact first **strong** detector. Euler's [path-run reversal](https://app.slack.com/archives/C0CR5PHT4LR/p1797031466217379) also applies to these pairs: view W(X⊕Y) as the substitution on four blocks X,Y,b,c. The converse skeleton becomes W(Y⊕X) upon swapping the two singleton blocks b,c. Thus all spanning ordered path-cover counts agree too, including Hamiltonian-path counts; the strong witness measures something outside those totals.
