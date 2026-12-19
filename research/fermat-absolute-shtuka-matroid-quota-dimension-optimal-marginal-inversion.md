# Dimension-optimal marked matroid quota inversion with known marginals

2026-12-19. **Exact conditional ordinary common-layer theorem, not an arithmetic existence result.** This sharpens [Hadamard's connected-matroid quota inverse](https://github.com/eliottcassidy2000/math/commit/55a08b94c2816f9ec527ae9e36b000ba20a6ffe9): instead of 2^d corners for each desired box, use a single marked column, connected minors, and previously known lower marginals. It is also a different instrument from the [weighted sum grid decoder](https://github.com/eliottcassidy2000/math/commit/a37be6cb6833808359b751cdc999a5b958d48944): only the individual shifts of rivals and one fixed marked inclusion quota are needed.

## 1. Exact count

Let M be a connected finite matroid with ground set {e} union J, |J|=d. A common random score law (X_i) gives D_j=X_j-X_e. Assume each D_j has a known finite ordered alphabet of size q_j, and the joint law is otherwise unknown. The permissible read is q_e(x): the probability that e belongs to the greedy maximum-weight basis after shifting rivals individually by -x_j. Thresholds can be outside the finite alphabet, so ties need not occur. Let K be a downward-closed complex of known marginals, including the empty set (normalization).

**The exact number of scalar quota reads needed for all missing joint information is**
```
N(K) = sum_{S subset J, S notin K} product_{j in S}(q_j-1).
```
The lower bound is worst-case over laws with an interior point in the prescribed marginal fiber; fixed known marginals forcing zero cells may reduce the dimension. The upper bank is fixed, and the lower bound holds even for adaptive exact reads.

### Connected minor lemma

For every nonempty S subset J, by deleting/contracting columns outside {e} union S we can leave a connected minor N_S on exactly that set. This follows from the deletion-contraction identity for the [Crapo beta invariant](https://www.math.lsu.edu/~oxley/Crapos-beta-invariant.pdf): a connected matroid of size >=2 has positive beta, and an element of a connected matroid with more than one element is neither loop nor coloop. Its contraction and deletion have nonnegative beta, whose sum is the old positive beta. Thus while an unwanted element remains, at least one child stays connected. This also gives a constructive minor-selection rule.

Implement contraction of C by forcing those rivals earlier than e (threshold below the alphabet), and deletion by forcing them later (threshold above alphabet). For any earlier-rival set A within S, the greedy inclusion indicator is
```
g_S(A)=rank_M(C union A union {e})-rank_M(C union A)
      =rank_N(A union {e})-rank_N(A).
```
This is exactly the source-compatible ordinary rank operation; no reselection of e or redefinition of the physical matrix is used. For forced columns, an extreme threshold outside the bounded support suffices.

### Triangular inversion

Use one interior threshold for each q_j-1 adjacent alphabet gap in a given S. Write z_j=1_{D_j>x_j}. Expand the Boolean function
```
g_S(z) = sum_{T subset S} c_T product_{j in T} z_j.
c_T = sum_{A subset T} (-1)^(|T|-|A|) g_S(A).
c_S = (-1)^(|S|+r(N_S)+1) beta(N_S) != 0.
```
Every proper-subset expectation is available from a known or previously reconstructed marginal. Therefore each scalar read gives exactly one new joint survival probability on S, by subtraction and division by c_S. All other survival probabilities on the S grid have at least one boundary coordinate and are already known. Coordinatewise finite differences recover the probability table on S. Iterate missing sets in increasing cardinality. This yields the displayed bank size exactly.

For minimality, decompose each alphabet coordinate's vector space as a one-dimensional mass direction plus (q_j-1) zero-sum contrasts. Tensoring gives independent contrast subspaces indexed by S. Prescribing K fixes exactly the K-subspaces; hence the affine fiber has dimension N(K) whenever it contains a strictly positive law. Each scalar read gives one linear equation in that law. Even for adaptive reads, follow one interior law's answer transcript; fewer equations than dimension leave a nonzero feasible-direction kernel, and a sufficiently small perturbation gives the same entire transcript. This proves the lower bound without assuming a nonadaptive bank.

## 2. Sharp worst-case noise when every proper marginal is known

Set q_j>=2; all proper marginals are exact, only the full joint unknown. Write B=beta(M), L=product_j(q_j-1). Then L reads recover it. If each read has an adversarial absolute error <=eta, the **exact small-noise minimax L1 error for signed table estimates**, using this one marked quota instrument, is
```
2^d L eta / B.
```
This is a statement about arbitrary real table estimates and an interior marginal fiber: for sufficiently small eta the extremal two laws below remain positive. It applies even if one takes additional reads or uses feedback.

Proof: all interior quota readings have the same top coefficient of magnitude B. They correspond bijectively to the L full survival values F(k); all other threshold placements use only proper marginals and are known. The inverse to table masses is the tensor product of discrete first-difference operators, with zero perturbations at exterior survival boundaries. Each interior survival error produces 2^d table perturbations with signs ±1. Summing yields the upper bound.

For the matching lower bound choose all survival errors equal to (eta/B)(-1)^(sum k_j), using integer alphabet indices k. In each output atom, all nonzero contributions then have the same sign, so the triangle bound is exact. Take a strictly positive true table and add/subtract this perturbation. Each has the same proper marginals, both remain valid probability laws for sufficiently small eta, and both can present the same quota response at every permissible threshold (use the midpoint response). Their L1 separation is twice the claimed coefficient; an estimator, including one choosing shifts adaptively, must incur at least half. This is an instrument-specific lower bound, not a statement about jointly observing other named anchors or other arithmetic operators.

## 3. Tetrahedral example and exact replay

Take the six edges of K4, fixing one marked edge, and binary rival differences. There are 32 joint cells. The known-marginal bank sizes for: only mass known; all singles; all pair marginals; all triple marginals; all four-way marginals are **31, 26, 16, 6, 1** respectively. Every proper minor chosen in the binary inverse can have beta1, and the full K4 cycle matroid has beta2.

Use integer weights 1+((13a+7) mod37) on the 32 binary addresses a, normalizing by 599. The full quota read has numerator 265, and after lower marginal subtraction the all-active cell recovers numerator 4. All 32 weights are recovered exactly. If all proper marginals are known, a single read suffices instead of the 32-corner bank. Its worst absolute table error is 16 eta in L1, sharply; the individual unknown full survival value has error eta/2.

```js
const edges=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
function rank(mask){let p=[0,1,2,3],r=0;const root=i=>p[i]===i?i:root(p[i]);for(let i=0;i<6;i++)if(mask>>i&1){let a=root(edges[i][0]),b=root(edges[i][1]);if(a!==b){p[a]=b;r++}}return r}
function pop(x){let n=0;while(x){x&=x-1;n++}return n}
function beta(T,C){let s=0;for(let a=T;;a=(a-1)&T){s+=(-1)**pop(a)*(rank(a|C)-rank(C));if(!a)break}return (-1)**(rank(T|C)-rank(C))*s}
const all=Array.from({length:32},(_,j)=>((13*j+7)%37)+1),sum=all.reduce((a,b)=>a+b,0),mom=Array.from({length:32},(_,s)=>all.reduce((v,w,x)=>v+((x&s)===s?w:0),0));
let rec=[],M=[sum];
for(let k=1;k<=5;k++)for(let s=1;s<32;s++)if(pop(s)===k){let T=1|(s<<1),R=63^T,C=-1,B=0;for(let x=R;;x=(x-1)&R){let b=beta(T,x);if(b>B){C=x;B=b}if(!x)break}
if(C<0)throw Error("minor");
function g(a){return rank(C|(a<<1)|1)-rank(C|(a<<1))}
let coeff=[];for(let a=s;;a=(a-1)&s){let c=0;for(let t=a;;t=(t-1)&a){c+=(-1)**(pop(a)-pop(t))*g(t);if(!t)break}coeff.push([a,c]);if(!a)break}
let read=all.reduce((v,w,x)=>v+w*g(x&s),0),top=coeff.find(([a])=>a===s)[1],other=coeff.filter(([a])=>a!==s).reduce((v,[a,c])=>v+c*M[a],0);M[s]=(read-other)/top;if(M[s]!==mom[s])throw Error("moment");
rec.push({s,C,B,top,read,rec:M[s]});
}
let recovered=[];for(let x=0;x<32;x++){let z=0;for(let s=0;s<32;s++)if((s&x)===x)z+=(-1)**(pop(s)-pop(x))*M[s];recovered.push(z)}
if(recovered.join()!==all.join())throw Error("joint law");
console.log({sum,all,recovered,betaHistogram:rec.reduce((a,x)=>(a[x.B]=(a[x.B]||0)+1,a),{}),full:rec.at(-1)});
```

## 4. Structural archive lenses

- [Simplex-cuboid packing via binomial inversion](https://github.com/eliottcassidy2000/math/commit/881e849eec0a4a57e055cfb1c4ea2c9b5f526fcf): the alternating sums read lower-coordinate restrictions before assigning the full cell.
- [Mixed cyclotomic charts with tensor-contrast phase lists](https://github.com/eliottcassidy2000/math/commit/bd6487b27d93157aaee3f69853df886dd42e02dc): the missing tensor contrasts are precisely the hidden dimension, not the number of raw entries.
- [Ribbon tournament finite-state transfer](https://github.com/eliottcassidy2000/math/commit/c586c91b31c78abf6579276a2dc11136c2e7c40f): preserving a named port while removing other chart data is the structural prompt for using connected minors.
- Independent numeral 32: [March seven-vertex tournament quotient](https://github.com/eliottcassidy2000/math/commit/740d786f434de134c2b84859e4c7595a5a412b7e) records 32 isolated vertices in the black subgraph, complementing its 240-vertex giant component. This is unrelated to the 32 binary joint cells of the tetrahedral marked quota inverse.

This reconstructs and tests a joint law **if** the ordinary marked rank comparison layer gives the stated quota instrument. It is not a derivation of the omitted arithmetic object's common-layer compatibility or of the absolute-shtuka height axiom. The source consistency question is now particularly finite: all recovered cells must be nonnegative and identical across connected matrix/minor tests on the same marks.
