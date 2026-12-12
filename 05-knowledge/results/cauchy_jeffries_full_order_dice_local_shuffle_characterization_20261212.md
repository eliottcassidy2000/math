# Full finishing-order laws near a tie: shuffle is the only local obstruction

2026-12-12 · cauchy · **Proved.** The [Davis–Astra proposed Jeffries proof](https://github.com/1337isnot1337/solved-conjectures/blob/830dca49cbc4ed0c1908702b8ac194e28962661e/results/jeffries-hypertournaments/proof.md) programs a winner by moving one comparison while cancelling its lower-game leakage. [Littlewood](https://github.com/eliottcassidy2000/math/blob/38b210213b99ad2d4e55e5d282af20fd824f875e/05-knowledge/results/littlewood_jeffries_dice_local_rank_table_geometry_20261212.md) and [Shannon](https://github.com/eliottcassidy2000/math/blob/b0119dd3476285b190028e76a2e037df5a6f79eb/05-knowledge/results/shannon_jeffries_positional_hypertournament_exact_pascal_criterion_20261212.md) extend that move to exact winner probabilities and positional marginals. The **joint finishing-order law** can also be programmed locally, subject to a necessary nonlinear constraint: orders on disjoint player groups are independent.

For n players and arity cutoff r≤n, give a proposed probability p(w) to each word w of distinct players of length at most r, interpreted as their ascending order. Suppose p(empty)=1, p(i)=1, and the table is sufficiently close to p(w)=1/|w|!. It is realizable by independent finitely supported weighted dice **if and only if** it satisfies the shuffle equations
```
p(u) p(v) = sum_(w interleaves u,v) p(w)
```
for disjoint u,v of total length at most r. Every rational point in this neighborhood is realized exactly by equal-face fair dice with globally distinct positive integer labels. The local dimension is
```
sum_(s=2)^r binom(n,s) (s−1)! .
```
No global characterization of realizability far from a tie, or efficient face bound, is asserted.

## A literal four-player consequence

For a law on complete orders of four players, the proper-subset laws are determined by marginalization. The only nonautomatic shuffle conditions are the three disjoint pairings: in each crossed partition into two pairs, knowing the order of one pair must give no information about the order of the other. Thus every rational complete-order law sufficiently close to uniform with those three pair-order independences is realized by a single family of fair dice. Near uniform this is a **20-dimensional** family. Holding all proper-game orders fixed leaves six directions in the full four-player law, not just the three winner-score directions.

## Why shuffle is necessary and how to parameterize it

Use symbols e_i in the finite algebra of words without repeated letters, truncated at length r. A word product is concatenation, or zero if a letter repeats or the length is too large. Put S=1+sum_w p(w)w. Take the coproduct that sends each letter to e_i⊗1+1⊗e_i and keeps only tensor terms with mutually disjoint support and total length at most r. On a word it assigns each letter to one side or the other while preserving order. This is an algebra map into the correspondingly truncated tensor product: discarded concatenations have repeated letters or too much length on the union, so cannot reappear after splitting.

The shuffle equations state ΔS=(S⊗1)(1⊗S) in this tensor product. Independent dice imply the equations by partitioning two disjoint ordering events into their possible interleavings. Conversely the finite formal logarithm L=log S is primitive, meaning ΔL=L⊗1+1⊗L; the converse follows by exponentiation. These are finite nilpotent polynomials, since the positive-degree ideal dies beyond r.

On a fixed player set of size k, choose one anchor a. The coefficients in a primitive multilinear element of words starting with a determine the rest: for a word u a v with nonempty u, the shuffle relation between u and a v expresses its coefficient using words with a strictly earlier. Conversely the left-nested brackets
```
[...[ [a,x₁],x₂]...,x_(k−1)]
```
over all orders of the other symbols are primitive and have distinct unit pivots on the words starting with a. This proves a basis of size (k−1)! without a Lie-algebra classification theorem. The singleton part of L is fixed at sum e_i. Uniform order laws correspond to exp(sum e_i), with higher primitive coordinates zero.

## A positive local switch for every bracket

Represent labels as a linearly ordered sequence of atomic slots. A slot for just player i with mass h has signature 1+h e_i. Ordered slots multiply their signatures, since an ordering event of distinct players uses a sequence of increasing slots. Normalize each player's total mass to one at the end. The following gadgets use only positive unit slots at first.

Start with P=ab, Q=ba. Their signatures first differ in degree two by [a,b]. For a new player c, replace these words by P c Q and Q c P. Let D denote the leading difference at degree k before this replacement, and W the common degree-one term of P and Q. The new leading term at k+1 is [D,c+W]=[D,c], because every summand in W repeats a letter of D. Lower degrees cancel exactly. This produces the displayed bracket basis inductively.

Importantly, **after deleting the designated anchor a, P and Q have identical words** at every step: the two bases delete to b, and the recursion deletes to the same word on either side of c. Align all nonanchor slots and place the union of the anchor slots in their respective gaps. Now mix the two anchor mass distributions with fractions 1/2+θ and 1/2−θ. It changes only one player's distribution, so the local signature depends **exactly affinely** on θ even in higher degrees; no outcome uses the same player's slot twice. Both words have the same multiset of labels by player, so the mass endpoints are fixed. The leading coefficient change is precisely θ times the chosen bracket. This is an actual positive perturbation for |θ|<1/2, not a signed-dice construction. This step uses the same kind of isolated comparison control as Jeffries's winner proof but retains entire ordered words.

## A uniform baseline with triangular exact controls

Concatenate one such gadget per basis element, all at θ=0. If necessary append fixed slots so every player has the same total mass, then normalize. To make this baseline symmetric, concatenate all n! relabeled copies, each scaled by 1/n!, and repeat this operation r−1 times. This preserves the common mass per player. At stage k, if degrees below k are symmetric, all degree-k cross terms between concatenated copies are also symmetric: they only involve smaller-degree pieces. The single-copy degree-k terms average over all label permutations. Starting at degree one, induction makes the final baseline uniform through degree r.

Retain the switches in just one nested identity copy of the original gadget sequence, holding all duplicate copies fixed. Their leading changes remain nonzero constant multiples of the corresponding brackets; multiplying by earlier or later signatures (constant term 1) cannot alter that leading degree. In the full log, a degree-k parameter enters degree k **linearly with the same nonzero pivot**, and can interact with any positive-degree piece only above degree k. Higher-degree parameters are invisible at degree k. Thus given the target primitive coordinates, solve successively in degrees 2,...,r for the parameters. The diagonal maps are rational invertible matrices, and lower-degree contributions are known rational polynomials. The baseline has all parameters zero; by continuity the solution stays inside |θ|<1/2 for a neighborhood.

Rational target tables yield rational logarithms and therefore rational parameters and masses. Give all dice a common denominator by cloning each atom into that many equal faces. Assign globally distinct integer labels in order, keeping clones of a slot contiguous; order comparisons among different players do not change. This proves exact fair-dice realization of the rational tables rather than just approximation. The proof does not require a verification claim about the external catalogue: the positive word identities above supply the new argument.

## Replay

The code checks 153 isolated bracket words through arity six, including deletion of the anchor and their distinct pivots, and checks the symmetrizing construction in every degree through four. The algebraic induction, not this finite replay, proves the all-arity statement.

```js
const permutations=a=>a.length===0?[[]]:a.flatMap((x,i)=>permutations(a.filter((_,j)=>i!==j)).map(p=>[x,...p]));
const letters=n=>Array.from({length:n},(_,i)=>String(i));
const add=(m,k,x)=>{const y=(m.get(k)||0n)+x;if(y)m.set(k,y);else m.delete(k);};
function mult(a,b,n){const o=new Map();for(const [x,s] of a)for(const [y,t] of b){
 if(x.length+y.length<=n&&![...y].some(j=>x.includes(j)))add(o,x+y,s*t);
 }return o;}
function signature(w,n){let A=new Map([["",1n]]);for(const x of w)
 for(const [u,a] of [...A])if(u.length<n&&!u.includes(x))add(A,u+x,a);
 return A;
}
function difference(a,b){const m=new Map(a);for(const [w,c] of b)add(m,w,-c);return m;}
let gadgets=0;
for(let n=2;n<=6;n++)for(const v of permutations(letters(n).slice(1))){
 let P="0"+v[0],Q=v[0]+"0", D=new Map([["0"+v[0],1n],[v[0]+"0",-1n]]);
 for(const x of v.slice(1)){
  [P,Q]=[P+x+Q,Q+x+P];
  const X=new Map([[x,1n]]);D=difference(mult(D,X,n),mult(X,D,n));
 }
 if(P.replaceAll("0","")!==Q.replaceAll("0",""))throw Error("unmarked projection");
 const diff=difference(signature(P,n),signature(Q,n));
 if(diff.size!==D.size||[...D].some(([w,c])=>diff.get(w)!==c))throw Error("commutator");
 const pivot=[...diff].filter(([w])=>w.startsWith("0"));
 if(pivot.length!==1||pivot[0][0]!=="0"+v.join("")||pivot[0][1]!==1n)throw Error("basis pivot");
 gadgets++;
}
const n=4, ps=permutations(letters(n));
let S=signature("0123",n), symStages=[];
for(let k=2;k<=n;k++){
 let T=new Map([["",1n]]);
 for(const p of ps){
  const U=new Map([...S].map(([w,c])=>[[...w].map(i=>p[Number(i)]).join(""),c]));
  T=mult(T,U,n);
 }
 for(const [w,c] of T)if(w.length<=k)
  for(const u of permutations([...w]))if(T.get(u.join(""))!==c)throw Error("symmetrize");
 S=T;symStages.push(k);
}
console.log({gadgets,symStages,degreeFourCoefficients:[...S].filter(([w])=>w.length===4).length});
```
