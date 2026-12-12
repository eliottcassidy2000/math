# Shuffle identities are the exact local constraints on full dice orders

The corrected [Davis–Astra proof of Jeffries's conjecture](https://github.com/1337isnot1337/solved-conjectures/blob/830dca49cbc4ed0c1908702b8ac194e28962661e/results/jeffries-hypertournaments/proof.md) prescribes rankings of winner probabilities. [Shannon's Pascal test](shannon_jeffries_positional_hypertournament_exact_pascal_criterion_20261212.md) gives the compatible single-player position scores. Now retain the **entire order law** on every subset of at most r players, not just its winner or positions.

**Local realization theorem.** For fixed n,r with 2<=r<=n, every rational order table sufficiently close to the uniform table and obeying the disjoint shuffle identities is realized exactly by fair dice with positive distinct integer labels. For real data in the same neighborhood there is an exact realization by finite positively weighted dice. The identities are necessary globally; global sufficiency, a face budget uniform in the target denominator, and a short compiler are not asserted.

Index the table by words w of distinct players in increasing face order, with p_empty=1 and p_i=1. For any nonempty words u,v on disjoint players with total length <=r, the identities are

    p_u p_v = sum_(w a shuffle of u,v) p_w.

They express independence of the two disjoint restricted order events. In particular they include marginal consistency by repeated summation. The local dimension with unit singleton masses is

    sum_(s=2)^r binom(n,s) (s-1)!.

For four players with every lower-order distribution fixed, six independent top directions remain. Three of those six can vary while **all winner probabilities and all single-player positional probabilities remain fixed**. Thus the collection of winner or positional tables still misses genuine four-way information.

## 1. The ordered face word is a polynomial carrier

Let A be the finite associative algebra with basis the words on distinct players of length <=r, including the empty word. Multiply by concatenation, but set the product to zero if a letter repeats or the length exceeds r. Write X_i for the one-letter element. For a face of player i with mass t, write 1+t X_i. Multiplying these factors in increasing face-label order gives a signature g; its coefficient at w is p_w. Expansion chooses one face from each relevant die, with exactly the specified ordering.

For disjoint U,V whose union has size <=r, first project to their union, then send letters in U to the first tensor factor and letters in V to the second. This is an algebra homomorphism because the two letter sets are disjoint. A table's shuffle identities say exactly that its image under each such homomorphism is g_U tensor g_V, where subscripts denote restriction. These objects form a group under multiplication: restriction, the homomorphisms, and inversion all commute. A single face factor has the property, as does a product.

Because the positive-degree ideal is nilpotent, exp and log are finite polynomials. Applying log to a shuffle-compatible element shows that each homogeneous support component of log(g) has zero sums over all nontrivial disjoint shuffles. The reason is that log(g_U tensor g_V)=log(g_U) tensor 1 + 1 tensor log(g_V); the two factors commute. Conversely those linear conditions on log imply the shuffle identities by exponentiation. This is the multilinear setting of [Ree's shuffle/Lie correspondence](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/generalized-lie-elements/C9EAD4B5DA0F29AEA01F90E4770C1796), but there is a direct basis proof here.

Fix a nonempty support S and a distinguished i in S. A zero-shuffle tensor is determined by its coefficients of words ending in i. For a word x i y with y nonempty, apply the zero sum for shuffling x i with y. The one term with i in its given position is x i y; in every other term i is strictly farther right. Descend by position from the known final-i coefficients. For each permutation a_1,...,a_(s-1) of S without i, the right-nested commutator

    [X_(a_1), [X_(a_2), ... [X_(a_(s-1)), X_i] ...]]

is primitive (mixed tensor terms in the coproduct cancel because opposite factors commute), with exactly one final-i word, of coefficient one. These are a basis. Let L_i be the span of all such primitive support components containing i. Each product of any two elements supported on words containing i is zero in A. The basis count at every support gives the asserted dimension; the singleton conditions are just the degree-one coordinates of log(g).

## 2. A positive rational baseline with enough independent face moves

For each i, varying marked face masses of **only that player** is exactly linear, not just differentiable to first order: any cross term in two such variations has two occurrences of i and vanishes. If g is the original signature and P_j the product before the j-th marked i-face, the exact effect of changes delta_j is

    g_new = (1 + sum_j delta_j Ad_(P_j)(X_i)) g,

where Ad_P(Y)=P Y P^(-1). This follows at each face by factoring the unchanged suffix; unchanged copies of X_i cannot contribute to the same multilinear term. The directions are in L_i and all coefficients are rational at rational face masses.

There exists a finite face schedule with positive rational masses for which the marked directions span L_i for every i. First allow signed masses to find a witness for one i. In this algebra

    Ad_(1+X_a)(Y) - Y = [X_a,Y]

because any term with two a's vanishes. By expansion of the commutator basis, the conjugates by finite products of factors for other players span L_i. Visit a finite list of such prefix elements P in a word by multiplying from the current prefix to the next; inverses just use factors with negative mass. At each visited prefix reserve an i-face with mass zero for this witness. The corresponding direction bank spans L_i. A maximal minor of this bank is a nonzero polynomial in the masses, since inverse factors are polynomials too. It cannot vanish on the entire positive orthant, so this very schedule admits positive rational masses with that minor nonzero. Concatenate one such block per i. Its outside prefix conjugates its directions by a fixed invertible operator on L_i, preserving span. Normalize each player's total mass to one by scaling that player's coordinate; this preserves rank.

We can make the baseline exactly permutation-fair while keeping all its move banks. (General permutation-fair dice constructions are studied by [Michael Purcell](https://doi.org/10.1080/00029890.2024.2345576).) Suppose a schedule is already uniform through length k-1. Concatenate all n! player-relabeled copies, starting with the identity copy, each rescaled by 1/n!. Through degree k-1, every factor's signature is the corresponding part of exp(sum_i X_i/n!). At degree k the difference from the exponential adds across the factors; it is symmetric under every relabeling. Hence all order words on each k-set have the same coefficient. Since coefficients sum to one on that set, it is uniform. Iterate k=2,...,r. The original reserved words persist in the identity prefix, and scaling acts by an invertible linear map on each direction space. All masses remain positive rational.

## 3. Program the whole table, one player at a time

Let h be a target table obeying the identities, close to the uniform baseline g. Work in the fixed order i=1,...,n. At step i, assume the current table agrees on the first i-1 players. Restrict current and target signatures to the first i players. Their ratio h_restricted g_restricted^(-1) restricts to the identity after omitting i. It is shuffle-compatible, so its log lies in L_i of that restricted algebra; since the ideal of terms containing i has square zero, the ratio is 1 plus that log.

The reserved i-face directions, projected to the first i players, span this restricted L_i at the baseline: the full L_i projects onto it by its commutator basis. The relevant minor stays nonzero for nearby face masses. Solve the linear system for delta at the current schedule, using the exact formula above. This realizes the target on the first i players while preserving the old restrictions. Direction matrices and right sides are rational for rational data, and choose a square minor that is invertible at the baseline. Each step has a continuous zero correction when the target is uniform; finitely many steps therefore work with positive masses on a whole neighborhood.

At the end each target singleton has total mass one. Clear denominators, turning each weighted face into a consecutive block of equally likely distinct labels, with blocks in the old order. Independent one-roll comparisons between dice do not see any order inside a single cloned face block. This gives ordinary fair dice for rational data and closes the exact rational, not just real or asymptotic, version of the local statement.

## 4. The three missing four-way modes

At n=r=4 and fixed lower readouts, L on all four letters has dimension 3!=6. For a partition of the four letters into two unordered pairs, take [[X_a,X_b],[X_c,X_d]]. These give three independent directions: each is supported on words whose first two and last two letters comprise that partition, and the supports of the three partitions are disjoint. In every such vector the coefficients at words with a fixed last player add to zero, by antisymmetry of the other pair. Thus small rational multiples leave every winner probability untouched. All single-player position probabilities are fixed as well by the previous Pascal formula.

The three independent winner directions exist by the exact local winner construction in the corrected Jeffries framework (or the rational box in Shannon's note). Holding lower data fixed, the winner map therefore has rank three, so the three commutators span its whole invisible subspace. For example a tiny positive and negative perturbation along [[X_1,X_2],[X_3,X_4]] gives two exact rational realizations with identical winner and positional tables but different full four-player order probabilities. This is a matrix/word dictionary lift, not an arithmetic shtuka construction.

## Replay

A concrete positive length-256 schedule has all four marked direction ranks 16 (checked mod 101, hence also over Q by the dimension bound). Three rounds of symmetrization produce an exact uniform signature with 884,736 faces per player in the integer-count normalization. The replay also checks all three invisible commutators against the winner sums.

```js
const n=4,W=[""];
function extend(s){for(let i=0;i<n;i++)if(!s.includes(i)){const t=s+i;W.push(t);extend(t);}}
extend("");
const I=new Map(W.map((s,i)=>[s,i])),N=W.length;
const mask=W.map(s=>Array.from(s).reduce((m,i)=>m|1<<Number(i),0));
const routes=W.map((s,i)=>W.flatMap((t,j)=>mask[i]&mask[j]?[]:[[j,I.get(s+t)]]));
const z=()=>Array(N).fill(0n),one=()=>{const a=z();a[0]=1n;return a;};
const letter=(i,t)=>{const a=z();a[I.get(String(i))]=t;return a;};
function mul(a,b){const c=z();a.forEach((x,i)=>{if(x)for(const [j,k] of routes[i])if(b[j])c[k]+=x*b[j];});return c;}
const sub=(a,b)=>a.map((x,j)=>x-b[j]),br=(a,b)=>sub(mul(a,b),mul(b,a));
const fac=[1n,1n,2n,6n,24n];
const perm=W.filter(s=>s.length===n);
let seed=2105;
function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return Math.floor(seed/2**32*n);}
let g=one(),ginv=one(),m=0n;
const C=Array.from({length:n},()=>[]);
for(let rep=0;rep<64;rep++){
 const p=perm[rnd(perm.length)];
 for(const ch of p){
  const i=Number(ch),e=letter(i,1n);
  C[i].push(mul(mul(g,e),ginv));
  const plus=one(),minus=one();plus[I.get(ch)]=1n;minus[I.get(ch)]=-1n;
  g=mul(g,plus);ginv=mul(minus,ginv);
 }m++;
}
const mod=101n, norm=x=>(x%mod+mod)%mod;
function rank(rows){let k=0;const a=rows.map(r=>r.map(norm));for(let j=0;j<N&&k<a.length;j++){
 let u=k;while(u<a.length&&!a[u][j])u++;if(u===a.length)continue;
 [a[k],a[u]]=[a[u],a[k]];
 for(let t=k+1;t<a.length;t++)if(a[t][j]){
  const p=a[k][j],q=a[t][j];for(let v=j;v<N;v++)a[t][v]=norm(p*a[t][v]-q*a[k][v]);
 }k++;
}return k;}
const dim=C.map(rank);
if(dim.some(x=>x!==16))throw Error("reserved directions");
for(let k=2;k<=4;k++){
 let h=one();
 for(const p of perm){
  const u=z();W.forEach((s,j)=>u[I.get(Array.from(s,i=>p[Number(i)]).join(""))]=g[j]);
  h=mul(h,u);
 }
 g=h;m*=24n;
 for(let j=0;j<N;j++)if(W[j].length<=k&&g[j]*fac[W[j].length]!==m**BigInt(W[j].length))
   throw Error("fail fairification");
}
const X=Array.from({length:n},(_,i)=>letter(i,1n));
const B=[[0,1,2,3],[0,2,1,3],[0,3,1,2]].map(([a,b,c,d])=>br(br(X[a],X[b]),br(X[c],X[d])));
if(rank(B)!==3)throw Error("invisible modes");
for(const v of B)for(let i=0;i<n;i++)if(perm.filter(w=>w.at(-1)===String(i)).reduce((s,w)=>s+v[I.get(w)],0n))
 throw Error("changed winner");
console.log({dim,uniformFaceCount:String(m),invisibleRank:rank(B)});
```
