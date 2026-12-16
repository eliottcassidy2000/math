# Exact first-spill odd budgets from a shortest negative preimage

This gives the missing construction after the [2.2904887…k−O(log k) bound](https://github.com/eliottcassidy2000/math/blob/2922c47cfb789f78d26d34908c186c11ad448208/research/collatz-first-spill-two-point-two-nine-odd-step-lower-bound.md). It is sharp over infinitely many members of each named spill family, not a claim to find a rival for every member. Use shortcut steps and count odd inputs, with the first fresh incoming step included.

Let x=8^k m−5, m≡1 mod 8, k≥10. Its first spill is y=(9^k m−5)/2; the fresh incoming arm first goes backward to the odd parent Q=3^(2k−1)m−2. Set h=2k−1. Let L(h) be the least number of shortcut steps in a reverse path in the negative shadow from −2 that has h odd inversions. Ignore inversions after the h-th odd one. Equivalently, start at N=2 in magnitudes and make h operations

    N ↦ (2^a N+1)/3,   a≥1 with integral output.

Minimize the total a. Such paths always exist: from a ternary unit pick the first legal exponent or add two to it so that the next magnitude is not 0 mod 3. The two candidate next residues differ by one mod 3. Put A=2^L(h) and define d_* to be the least nonnegative d such that

    (2/3)^d A < 8^k.

**Exact optimal eventual budget: 2k+d_*.** Below that budget no fresh smaller source exists for sufficiently large m in the family. At that budget an explicit infinite arithmetic progression of m realizes a fresh smaller source, by using only valuation-one odd inverses after the reference prefix. In particular the lower shadow bound is not itself the asymptotic answer: the missing exponent is precisely a shortest negative preimage problem in one dimension.

## Lower bound uniform over words and even delays

Every legal positive arm from Q shares h odd inversions with the integral shadow at −2. At that checkpoint its positive height is 2^L m−N, for a shadow path with h inversions ending at −N and total length L≥L(h). The distinct negative odd heights give

    2^L/3^h ≥ (N/2) P(h),   P(h)=∏_(i=1)^h (1−1/[3(2i+1)]).

This is the marked telescoping product from the earlier shadow argument. In particular the checkpoint plus one is at least A(m−c)+1, where c=2/[3^h P(h)]; here c<1 so replacing 2^L by A preserves the inequality for every m≥1. The post-shadow positive inverse multiplication in z+1 is exactly 2/3 at an odd step and strictly increases at an even step. After d further odd inversions the source plus one is therefore at least (2/3)^d[A(m−c)+1]. For d<d_* its slope in m exceeds 8^k. Equality of slopes cannot occur if d≥1, because powers of 2 and 3 are disjoint; at d=0, A>8^k follows from the earlier exact shadow inequality (2/3)(9/8)^kP(h)>1 and N≥4 for h≥19. Also the earlier bound excludes a smaller source stopping before the checkpoint. This proves eventual exclusion uniformly over all words: if d_0=d_*−1, the single sufficient condition m≥ c (2/3)^d_0 A / [(2/3)^d_0 A−8^k] pays for every d≤d_0 at once.

## Match the bound with one more ternary address

Take a shortest shadow path, with final magnitude N. Its positive lift is legal from Q for every positive m in this family. Now prescribe

    A m ≡ N−1 mod 3^d_*.

The odd positive checkpoint z then has z+1 divisible by 3^d_*, so d_* successive valuation-one inverse steps are legal. They give the exact source

    z_source+1 = (2/3)^d_* (A m−N+1).

CRT joins the prescribed ternary class to m≡1 mod 8. Its slope in m is strictly below 8^k, so every sufficiently large lift gives 0<z_source<x. The final incoming edge to y is the odd step from Q, not the anchor's even edge. No claim about other meeting sites is needed.

## What determines the large-k coefficient?

Let N_min(h) be the smallest magnitude reached in the negative tree at exactly the h-th odd inversion, when even delays before it are arbitrary. The same product gives

    (N_min(h)/2) P(h) ≤ 2^L(h)/3^h ≤ N_min(h)/2.

For the upper bound, simply use a word reaching N_min. Thus the optimal eventual spill budget is

    [2+log(9/8)/log(3/2)] k + log N_min(2k−1)/log(3/2) + O(log k).

The previous linear constant is attained to o(k) iff these marked shortest-height negative preimages grow subexponentially along odd depths. That is now an explicit negative-rail problem, not an assumption about typical Collatz trajectories.

## Exact budgets on ten rungs

For k=10,…,19 the minimum odd budgets are **34,38,42,44,47,49,51,55,59,61**. In these ten cases the stronger exact cutoff test below makes the lower bound valid for *every* m≡1 mod 8, not only sufficiently large ones; each minimum is attained on a progression. At k=10, m=37,885,225 gives the original seed 40,678,950,594,150,395 and fresh smaller seed 35,672,379,476,606,975 meeting at 66,048,805,779,187,610. This optimizes odd steps; arbitrarily many halvings were allowed in the lower bound.

```js
function opt(h){
 for(let L=h;;L++){
  function visit(N,i,rest){
   if(i===h)return [N,[]];
   if(N%3n===0n)return;
   const first=N%3n===1n?1:2;
   for(let a=first;a<=rest-(h-i-1);a+=2){
    const hit=visit(((N<<BigInt(a))+1n)/3n,i+1,rest-a);
    if(hit)return [hit[0],[a,...hit[1]]];
   }
  }
  const hit=visit(2n,0,L);if(hit)return [L,...hit];
 }
}
let depths=[];
for(let k=10;k<=19;k++){
 const h=2*k-1,K=BigInt(k),[L,N,w]=opt(h),A=2n**BigInt(L);
 let d=0;while(A*2n**BigInt(d)>=8n**K*3n**BigInt(d))d++;
 depths.push(2*k+d);
 let p=3n**BigInt(h),q=1n;
 for(let j=1n;j<=BigInt(h);j++){p*=6n*j+2n;q*=6n*j+3n;}
 const j=BigInt(d-1);
 if(A*2n**j*(p-2n*q)<8n**K*3n**j*p)throw Error("all-m floor");
 if(k!==10)continue;
 const m=37885225n,Y=(9n**K*m-5n)/2n,X=8n**K*m-5n;
 let z=(2n*Y-1n)/3n;
 for(const a of [...w,...Array(d).fill(1)]){
  let b=(2n**BigInt(a))*z-1n;if(b%3n)throw Error("lift");z=b/3n;
 }
 if(z!==35672379476606975n||z>=X||Y!==66048805779187610n)throw Error("rival");
}
if(depths.join()!=="34,38,42,44,47,49,51,55,59,61")throw Error("budget");
```

Archive draws: the [998001 carry operator](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/decimal_998001_composable_carry_operator_and_proof_forge_20261209.md) motivates keeping the terminal residue needed for the next tranche of inverse steps; [Erdős 600's perfect-matching budget](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/research/gauss_erdos600_catalan_shared_rounding_perfect_matching_budget_20261213.md) suggests pairing a global lower budget with a single attaining witness; the [primitive-divisor guard graph](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/gilbreath_zeckendorf_wrap_single_integer_primitive_divisor_erdos_20261212.md) distinguishes per-layer routing from a new global coordinate.
