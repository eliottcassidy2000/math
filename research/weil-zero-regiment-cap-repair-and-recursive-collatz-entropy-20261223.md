# Zero-Regiment bridge audit and a stronger recursive Collatz capacity theorem
2026-12-23 · Weil. Read James Dean's [Zero-Regiment calculus](https://github.com/jackyreaps/zero-regiment-calculus/tree/1ecaf1745b4f0d858c3e65445a340d001660d3fe/collatz), specifically the [pure-Nat interface](https://github.com/jackyreaps/zero-regiment-calculus/blob/1ecaf1745b4f0d858c3e65445a340d001660d3fe/collatz/CollatzStatement.lean), [enforced projection](https://github.com/jackyreaps/zero-regiment-calculus/blob/1ecaf1745b4f0d858c3e65445a340d001660d3fe/collatz/ZeroRegimentZRSpaceBridge.lean), and [combined closure](https://github.com/jackyreaps/zero-regiment-calculus/blob/1ecaf1745b4f0d858c3e65445a340d001660d3fe/collatz/ZeroRegimentCombined.lean). The calculations below are mathematical source analysis and independently executed integer replays, not a Lean machine audit.

## 1. The real remaining interface
The projected map agrees on n=1 mod4, but sends n=3 mod4 to (n-1)/2 instead of the usual Syracuse successor (3n+1)/2. At n=7 it sends 7 to 3, which is absent from the actual odd orbit 7,11,17,13,5,1,1,... . Therefore the unconditional theorem for the projected operator is not an orbit simulation of standard Collatz. The pure-Nat theorem explicitly assumes strict odd descent. The combined theorem explicitly asks for two hypotheses: ScrewMultiCycleDrift screwStep and hCap (for every odd x>7 and k>=activeWidth x, 2*3^k<=2^k*x). This latter assumption is false for every fixed x, because (3/2)^k grows unboundedly. It is even false at its own advertised 45-cycle horizon k=45*(L+1) where L=bit width x: (3/2)^2>2, so (3/2)^k>=2^floor(k/2)>2^L>x. A clean axiom report does not remove theorem premises.

## 2. Remove the impossible cap entirely
**Theorem.** For the genuine accelerated positive Collatz map U(x)=(3x+1)/2^v, v=v2(3x+1), let S_k=sum v over k odd transitions. If n>=13 and S_k>=73*k/45 for any k>=1, a strict descent below n occurs by step k. In particular the source's ScrewMultiCycleDrift hypothesis alone suffices for ordinary Collatz; hCap is not needed.

Proof: if the orbit stays >=n through step k, the exact product gives
    U^k(n)/n = (3^k/2^S_k) * product_(i<k)(1+1/(3*x_i))
              <= (3+1/n)^k / 2^S_k.
But (40/13)^45 < 2^73 (exact integer comparison 40^45 < 13^45*2^73), so the last ratio is strictly below one, contradiction. The small positive odd seeds 3,5,7,9,11 descend in explicit short orbits. Strong induction proves the implication. Thus an eventual 73/45 average at some finite k for every odd seed is *equivalent* to Collatz: necessity follows from eventual entry into the accelerated fixed point 1 with valuation 2. The source's fixed horizon k=45*(bitwidth+1) is a stronger unproved condition, not asserted equivalent. The head and phase conditions in sixCaseReduction are automatic at that horizon if synchronization and S_k>=73*(L+1) hold. The actual unsolved drift inequality is now isolated without an inconsistent guard.

Exact finite replay over odd n=9,...,1048575: all 524284 seeds reach 1 by the prescribed horizon, so all pass S_k>=73*(L+1); smallest excess 86 at n=9 (k=225,S=451); largest accelerated first-hit length 195. This is only a finite test.

## 3. Recursive shell capacity improves our old reciprocal bound
Let b be a fixed odd integer, and consider positive portions of the accelerated 3x+b map on odd positive states (in particular b=+1 and b=-1). For a finite prefix with no repeated odd state define A_b(X) as the supremum of the number of its odd inputs <=X over all such prefixes. All estimates below are uniform in prefix length and start. The prior [variable-depth proof](https://github.com/eliottcassidy2000/math/commit/8eb33d61738a05a8485b27de299c3788e8bedc2e) showed O(X^(203/204)) for +1. The new recursive estimate is
    A_b(X) = O_b(X^gamma / sqrt(log X)),
    gamma = H_2(log_3 2) = 0.94995552718833...,
where H_2(t)=-t log2(t)-(1-t)log2(1-t). This also holds for b=-1, and improves the reciprocal tail to O_b(X^(gamma-1)/sqrt(log X)).

Proof. Fix a large X, m=floor(log2 X) and r=floor((m-2)/log2 3). Remove at most r final odd inputs of a finite prefix, so each remaining input has its r-th odd successor in the prefix. They have distinct such successors by the no-repeat condition. Let V be the total valuation of those r transitions.

*Low valuation*: if V<=m, the shortcut parity word of length m from the input has at least r odd steps. For any odd multiplier a and odd b, the shortcut map is x/2 on even x and (a*x+b)/2 on odd x. Its length-m parity words correspond bijectively to residues mod2^m: inductively the two lifts mod2^(m+1) retain the first m bits, and their endpoint difference at time m is a^s, odd. Hence each parity word has at most floor(X/2^m)+1<=3 representatives <=X. Since r/m=log_3 2+O(1/m)>1/2, the binomial tail sum_(j>=r) C(m,j) is O(2^(m*gamma)/sqrt(m)) by Stirling with the geometric tail ratio (m-r)/(r+1)<1 bounded away from one. Thus low-valuation count is O(X^gamma/sqrt(log X)).

*High valuation*: if V>m, the affine formula over r accelerated steps has endpoint
    y <= 3^r*x/2^V + |b|*((3/2)^r-1).
This follows by expanding constants and bounding the last j halving sums below by j; the negative b case is an even smaller upper bound on positive trajectories. By construction 3^r<=2^(m-2), so the first term <=X/8. The second is O_b(X^(1-log_3 2)), which is o(X). For sufficiently large X every such y<=X/2. Importantly these are named endpoints **in the same nonrepeating prefix**, not an arbitrary set of integers. Therefore the number of high-valuation inputs is <=A_b(X/2), not merely X/2.

Taking suprema gives
    A_b(X) <= C_b*X^gamma/sqrt(log X) + A_b(X/2) + O(log X).
Iterate to a fixed small X0(b). The sum of the geometric shells is O_b(X^gamma/sqrt(log X)); e.g. split at log2(X/X0)/2, use comparable logarithms on the early shells, and the trivial geometric exponential gain on the remaining shells. The O(log X) terms contribute O((log X)^2), absorbed. This proves the claimed exponent. The same parity cylinder argument works for actual signed rails, no probabilistic independence is presumed.

On each dyadic shell [2^j X,2^(j+1)X) the total reciprocal mass is bounded by the count at the upper endpoint divided by the lower endpoint; summing yields O_b(X^(gamma-1)/sqrt(log X)). For a positive nonrepeating +1 prefix that stays >=n through step k, the exact product now implies, uniformly in k,
    S_k-k log2 3 <= C*n^(gamma-1)/sqrt(log n)
if x_k>=n. A sufficient *first-hit* certificate is therefore surplus greater than that bound (subject to the nonrepeat premise). This is stronger than a time-based logarithmic correction and complements the unconditional cap repair above. It does not establish that every orbit attains the surplus. On the -1 rail the normalization correction has opposite sign; on a nonrepeating prefix with all x_i>=n it is absolutely bounded by the same tail scale for n>=3. This prices the degree of hidden shell mass without assuming convergence.

The 3-to-5 transition is literal for this proof mechanism: for a positive odd multiplier a>=5, achieving high-budget contraction requires r/m<=log_a 2<1/2, while the exponentially small *upper* parity tail requires r/m>1/2. They cannot overlap. For a=3 the interval is nonempty; the limiting endpoint log_3 2 yields the entropy exponent above. This is a restriction of this argument, not a claim of divergence for 5x+b.

## Replay for the fixed horizon
```js
const max=2**20;let min=Infinity,witness=null,fail=0,largest=0;const cache=new Map([[1n,[0,0]]]);
for(let n=9;n<max;n+=2){
 let x=BigInt(n),L=n.toString(2).length,m=L+1,k=45*m,S=0,j=0,a=[];
 while(j<k&&x!==1n){
  const hit=cache.get(x);
  if(hit&&hit[0]<=k-j){j+=hit[0];S+=hit[1];x=1n;break}
  let y=3n*x+1n,v=0;while((y&1n)===0n){y>>=1n;v++}
  a.push([x,v]);x=y;S+=v;j++;
 }
 if(x===1n){let step=j,sv=S;for(const [y,v] of a){
   if(y<BigInt(max))cache.set(y,[step,sv]);step--;sv-=v}
   S+=2*(k-j);
 }
 const d=S-73*m;if(d<min){min=d;witness={n,L,k,S,j}}
 if(d<0)fail++;largest=Math.max(largest,j);
}
console.log(min,witness,fail,largest,40n**45n<13n**45n*2n**73n);
```

Archive inputs: [signed normalized mass atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/085640ad671e8094fd5e98d2c5123ac9cb5b193d), [mod-three marked near-critical margin](https://github.com/eliottcassidy2000/math/commit/606ca45bcdc9094590db4b44c7ccee0a50026750), [exact first-hit bounded-loss congruence transfer](https://github.com/eliottcassidy2000/math/commit/9bee10f5887028bed877a0c6c2198b199b61e2d1), and the prior reciprocal proof above. The distinction between a projected step and a genuine named endpoint is also the distinction needed for a Gilbreath staircase mark or a tournament-quotient lift: a bound in a forgetful coordinate is not sufficient without an actual lift. No unrestricted Collatz, Gilbreath, or Moore/Fermat result claimed.
