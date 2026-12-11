# Recursive operation tetrahedra: exact precision through the four carry terms

**Status:** proved for marked digit/block products and more generally rank-one product tables with marked valuations. Finite replay below. This is a finite gluing test, not an absolute-shtuka comparison theorem or a new operation on ordinary numbers.

## 1. Two triangles, four slots, and the actual operations

In the [original bucket construction](bucket_tetrahedron_absorption_carry_20261208/README.md), literal f is max for the absorption law, and the nondegenerate g reading stores both quotient and residue, x=r+Mk. Its four product slots for x=r+Mk and y=s+Ml are rs, rl, ks, kl, with weights 1,M,M,M². In the [Gaussian operation triangle](micro_macro_descent_atlas_20261205/EXPONENTIATION-TRIANGLE-AND-PUNCTURE-PRIMES.md), let z=a+ib and w=c+id. Write the four slots of the outer product as A=ac, B=ad, C=bc, D=bd. They obey:

    AD = BC
    X = A−D, Y = B+C
    X²+Y² = A²+B²+C²+D² = (a²+b²)(c²+d²).

The first formula is exactly the cancellation that gives the second. On b=d=1 the legs are the shifted product ac−1 and the sum a+c. On a repeated complex input, the hypotenuse of z^n is |z|^n. These are roles on a specified carrier, not a general claim that a^b is the hypotenuse of a+b and ab. Nor do the two Gaussian legs specify all four slots: z=1+2i,w=3+4i and z=1,w=−5+10i give the same two legs and different slots.

The same four slots form a directed-alternating rectangle in the bipartite graph of row and column factors. The underlying triangle and tetrahedron are different views: sum/difference and norm in the triangle; marked placement and determinant cancellation in the four-slot ledger. This complements [Lagrange’s four-channel cut](https://github.com/eliottcassidy2000/math/blob/2546d871bb60a586ac83c813ab79d8c7e1a9df37/05-knowledge/results/lagrange_recursive_tournament_operation_triangle_and_four_channel_cut_20261211.md): arbitrary tournament cut tables can have an independent zero-margin part, whereas the product table here is constrained by rank one.

## 2. Exact visibility theorem after recursive g splits

Split x,y into as many marked blocks as desired, using quotient/residue at each node of any fixed mixed-radix factorization. Keeping both marks makes regrouping lossless by Euclidean uniqueness. Either fold the radix weights into the factors or record them separately. Consider the resulting table X_ij = a_i b_j modulo p^k. The individual valuations alpha_i, beta_j are part of the marks, capped at k. A slot with alpha_i+beta_j>=k is forced zero. Every live slot has normalized unit value u_i v_j of target precision t_ij=k−alpha_i−beta_j, where a_i=p^alpha_i u_i, b_j=p^beta_j v_j. A report of q unit digits is a residue modulo p^q, with 0<q<=t_ij. The low digits before removing the known factor of p are not part of q.

**Theorem.** For a target live slot (i,j) with requested unit precision t<=t_ij, let

    h = min(t, max_paths min_edges q_e),

where paths are between row i and column j in the report graph, and the maximum of an empty set is zero. If the reports are consistent, the attainable target values are exactly one congruence class of units modulo p^h, reduced to precision t. For h=0 all units are attainable. In particular the number of possible residues is p^(t−h) for h>=1, and (p−1)p^(t−1) for h=0. This count covers the degenerate case in which a single unit mod 2 is forced even without a path.

Proof: assign a vertex potential U_i=u_i to each row and V_j=v_j^(−1) to each column, so edge value is U_i/V_j. Along a path, alternating multiplication and division determines the target ratio to the least precision seen there. After comparing with any one realization, a second realization amounts to multiplying each potential by a unit lambda_v satisfying lambda_r=lambda_c modulo p^q on every reported edge. If h<t, take the component of row i in the graph consisting of edges of precision >=h+1, and multiply all its potentials by any common unit lambda congruent to 1 mod p^h (any unit if h=0). No edge crossing that component has precision exceeding h. Column j is outside the component. Thus every stated ambiguity occurs. The proof works with units lifted to modulo p^k, and reducing a scaled factor gives exactly the marked input. With a composite modulus, apply separately to each prime power and combine the resulting fibers by CRT for the modular table; this does not assert realizability by digits restricted to a smaller integer interval.

At each finer precision ordinary f=max chooses the strongest available path; min is the series operation. The two obey the ordinary max/min distributive rules, so collapsing subnetworks to their terminal precisions before recombining gives the same result as keeping all their edges. Hence recursive g is associative on the data, while max/min gives exact compositional visibility of its reports. Absolute-shtuka relevance is limited to a concrete finite multiplicative model of gluing with unequal local precisions.

## 3. Cycle checks and an optimal reporting pattern

**Existence.** Normalize each report and orient it as row potential / column potential. A report collection is consistent exactly when in every cycle its oriented unit product is 1 modulo p^(minimum precision on the cycle). Necessity is telescoping. For sufficiency, take a maximum-precision spanning forest by adding edges in descending precision whenever they join two components. Every omitted edge of precision q joins vertices connected in the forest using edges of precision at least q. Independently lift the forest edge labels arbitrarily to units modulo p^k and integrate along the forest. Each omitted label is correct by its fundamental cycle. This also proves that the forest retains all information in all consistent reports, at all depths. In the equal-precision field case this reduces to the usual rank-one completion via alternating cycle products.

For a full table at fixed marked valuations, choose a minimum-valuation row i0 and column j0. If there are live slots, retain the live entries of the cross (i0,j) and (i,j0). Every live off-cross entry is reached by a three-edge path through (i0,j0) whose three precisions are all at least that entry's precision, by minimality of alpha_i0 and beta_j0. The cross therefore reconstructs every live entry. Removing isolated vertices, it has m+n−1 entries for m active rows and n active columns. This many is necessary for determination of the normalized table over odd p, since disconnected observed vertices joined by a live edge leave at least two possibilities. Over p=2 sharpen that count: discard the entries of target precision one (their normalized residue is fixed); apply the same cross argument and necessity to the support of precision >=2. No cross entry in that reduced support is required if the support is empty.

**Three slots can fail to recover the fourth even though all four belong to a rank-one table.** Modulo 27 take (a_1,a_2)=(1,3), b_2=3, and b_1=1 or 10. The three reports other than X_11 are 3,3,9 in both tables and X_11 is 1 versus 10. In fact X_11 can be any unit congruent to 1 mod 3, giving nine possible residues. By contrast the three entries through the unit pivot determine the lower-right entry outright. This is the sharp distinction between having a triangular set of three reports and having the right three reports.

## 4. Reusable principle and replay

A scalar closure can hide the mark that controls reconstruction. Keep the marked four slots, check relations by cycles at their weakest common precision, and reconstruct by the strongest surviving path. On an unmarked tournament cut, do not impose rank one; the next proof question is to find native structural constraints on the interaction, for which the same report pattern could be tested against explicit non-rank-one counterexamples.

An independent exhaustive replay groups normalized 2×2 tables by all report transcripts for every precision quadruple, and compares the number of possible values of each of the four target units with the formula. It checks 469,032 nonempty transcript/target fibers, including p=2.

```js
let groups=0;
for(const [p,k] of [[2,3],[3,2],[5,2]]) {
  const N=p**k,U=Array.from({length:N},(_,i)=>i).filter(i=>i%p);
  for(let code=0;code<(k+1)**4;code++){
    let h=code,q=Array.from({length:4},()=>{const x=h%(k+1);h=Math.floor(h/(k+1));return x});
    let grids=Array.from({length:4},()=>new Map());
    for(const b of U)for(const c of U)for(const d of U){
      const E=[c,d,b*c%N,b*d%N], key=E.map((x,i)=>x%p**q[i]).join(",");
      for(let i=0;i<4;i++){let S=grids[i].get(key);if(!S)grids[i].set(key,S=new Set());S.add(E[i]);}
    }
    for(let i=0;i<4;i++){
      let t=Math.max(q[i],Math.min(...q.filter((x,j)=>j!==i)));
      let expected=t? p**(k-t):U.length;
      for(const S of grids[i].values()){if(S.size!==expected)throw Error([p,k,q,i,S.size]); groups++;}
    }
  }
}
console.log(groups);
```
