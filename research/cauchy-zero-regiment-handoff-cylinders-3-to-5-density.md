# Zero-regiment handoffs: an exact cylinder code, 3→5 drift threshold and cap-free descent density

2026-12-23, Cauchy. Source: James Dean's [zero-regiment Collatz stack](https://github.com/jackyreaps/zero-regiment-calculus/tree/main/collatz), particularly [BoundaryHandoff](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentBoundaryHandoff.lean), [ScrewState](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentScrewState.lean), [Combined](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentCombined.lean), [ZRSpaceBridge](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentZRSpaceBridge.lean), and [CollatzStatement](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/CollatzStatement.lean). This is a static source-level mathematical audit and independent extension; no Lean build is claimed.

## 1. The exact gap, and a usable part of the construction

The source's final pure-Nat theorem `standardCollatz_of_odd_descent` assumes odd first descent. Its projected operator on n=3 mod4 changes the genuine Syracuse step (3n+1)/2 to (n-1)/2; the difference is n+1. Thus termination of the projected strict-decrease map does **not** prove termination of standard Collatz. Its noninjective geometric projection also does not supply orbit simulation.

The condition `TwinHeadLockSync` for odd n>7 requires some k>=activeWidth(n) with both 2^k*n>=2*3^k and 2^S_k>=2*3^k. It is actually false, not just unproved:
- n=9 has width4; already 2^4*9<2*3^4, and the ratio decreases for all larger k.
- n=27 has width5 and the only capacity-admissible horizons are k=5,6; the exact cumulative valuations are 6,7, neither sufficient. Its endpoint at k=41 does descend, but the capacity inequality in Paper 16's worked trace is false there.
- For **every** positive n of binary width L, if k>=2L then 2*(3/2)^k>2^L>n. Thus the proposed screw horizon k=45(L+1) can never satisfy the capacity premise, irrespective of its valuation count.

This does not refute the Collatz conjecture. It identifies a precise barrier to the claimed closure and suggests removing capacity from the density argument while preserving the actual handoff transitions.

## 2. The generalized exact handoff cipher

Take odd multiplier a>=3 and c in {-1,+1}. On odd positive input x define
 T_(a,c)(x)=(a*x+(a-2)c)/2^v, v=nu2(a*x+(a-2)c).
The a=3,c=+1 and a=3,c=-1 cases are the two signed Collatz rails. For c=-1, handle x=1 as an already stopped input. Write x+c=2^m q, q odd, m>=1. The first m-1 odd steps have v=1; the mth has v=1+w where w=nu2(a^m q-c)>=1. Consequently the exact handoff endpoint is
 H_(a,c)(x)=(a^m q-c)/2^w,
 with total m accelerated steps and dyadic exponent m+w.
In the shifted coordinate:
 H(x)+c = (a^m/2^(m+w))*(x+c)+c*(1-2^-w).
For plus sign the offset is positive; for minus it is negative. Every intermediate step before the endpoint increases for odd x>1. Thus the first strict descent below the original positive starting value can be searched *at handoff endpoints*, without modifying the orbit or dropping its additive receipt. If the trajectory reaches 1 in an intermediate step, that is already descent.

**Cylinder theorem.** A specified label (m,w) is equivalent to one odd residue
 x = 2^m a^(-m)*(c+2^w) - c mod 2^(m+w+1),
where the inverse is taken modulo 2^(w+1). On this cylinder, advancing the input by 2^(m+w+1) advances the output by 2*a^m. Because a is odd, the output runs bijectively through odd residue digits. Hence, inductively, any list of r prescribed handoffs with total exponent S=sum_i(m_i+w_i) occupies exactly one odd residue modulo 2^(S+1). Its relative measure among odd inputs is 2^-S.

This proves exact iid geometric(1/2) m and w in the 2-adic cylinder law, *not* independence of deterministic positive-integer trajectories. The exceptional undefined 2-adic point at x=-c and its inverse images form a null set. It also gives a canonical prefix code of entropy four bits per handoff: each independent geometric mark has entropy E[m]=2 bits and E[w]=2 bits.

For audit, at precision L and r handoffs the total number of odd residues with S<=L is exactly
 sum_(s=2r)^L binom(s-1,2r-1) 2^(L-s).
This finite formula follows from encoding the 2r positive valuations, not an asymptotic independence approximation.

## 3. Exact 3→5 information/drift boundary

The multiplicative slope of a handoff is A=a^m/2^(m+w). Under the exact cylinder law,
 E[log_2 A]=2 log_2 a-4=2 log_2(a/4).
Thus a=3 has negative drift, and every odd a>=5 has positive drift. This is a literal transition across 4: an average four binary bits are spent per macro step, while the a-adic multiplication supplies 2 log_2 a bits. It gives an arithmetic/information counterpart of the archived 3→5 Moore hinge; no equivalence to graph existence or conclusion about exceptional integer starting values is assumed.

The moment generating factor is also exact:
 E[A^theta] = ((a/4)^theta)/[(2-(a/2)^theta)(2-2^-theta)]
whenever both geometric series converge. At a=3, theta=1/2 gives 0.864019...<9/10. By independence of the cylinder labels, the fraction of r-handoff cylinders (weighted by measure) whose total slope is >=1 is at most (9/10)^r.

## 4. A cap-free quantitative first-descent density theorem

For a=3 and either sign, among integers 1<n<=X, all but O(X^(1-eta)) have an actual iterate strictly below n after at most O(log X) elementary moves, with one explicit non-optimal exponent
 eta=log(10/9)/(8 log 6)>0.
This is an elementary handoff-based density variant of [Terras' classical stopping-time work](https://matwbn.icm.edu.pl/ksiazki/aa/aa30/aa3034.pdf), not a new proof of universal convergence or a claimed best exponent.

Proof for the harder plus sign (the same absolute offset bound works for minus). Fix
 L=floor(3 log X/(4 log 6)), r=floor(L/6).
Consider the first r handoffs on each odd input; a trajectory already hitting 1 has succeeded. The event S>L has exact relative residue measure bounded using the generating function for the sum of 2r geometric variables. At z=6/5 its single-variable generating factor is 3/2, hence
 Pr(S>L) <= (3/2)^(2r) (6/5)^(-L) <= (9/10)^(L/6)
(the last inequality follows by raising the base inequality to power six).
The total multiplier A_total >=1 event has cylinder measure <=(9/10)^r.

For the remaining finite cylinder bank S<=L, K=sum m_i<=S, and A_total=3^K/2^S<1. Exact affine iteration gives
 2^S T^K(n)=3^K n+C, |C|<=2^S*(3^K-1)/2 <6^L.
Indeed each affine summand is 3^(K-1-i)2^(S_i) times ±1. Since 2^S-3^K is a positive integer, all n>6^L in these cylinders genuinely descend. No false fixed capacity assumption occurs; this keeps the entire additive term. Ordinary elementary moves to that endpoint number K+S<=2L. For even n a halving is already strict descent.

Each event with S<=L is a union of cells modulo 2^(L+1), as is its complement. Its count up to X differs from its odd-residue proportion times the odd sample size by at most 2^L. The small n<=6^L contribute at most X^(3/4). Thus the exceptional fraction is O((9/10)^r + (9/10)^(L/6)+2^L/X+X^(-1/4)). With these choices the slowest rate is O(X^-eta). QED.

This yields a rigorous density-one finite certificate without pretending that the remaining exceptional set is empty. To prove standard Collatz one must still force every positive integer through a genuine descending handoff, or establish an equivalent uniform constraint on the exceptional addresses. For the signed minus map there are also nontrivial known cycles, underscoring why density-one first descent is not universal collapse.

## 5. Exact replay

The following direct enumeration independently checks the handoff formula and cylinder measure for both signs, multipliers 3/5/7, r=1,2,3 at precision12. It uses positive lifts of each odd residue, so no ambiguous terminal zero state occurs in the checked budget. The exact residue totals are 4083,3797,2510 and numbers of labels 66,495,924, respectively. Every cylinder has the stated multiplicity.

```js
function check(a,c,L,r){let counts=new Map(),total=0,bad=0;
 function val2(x){let n=0;while(x%2n===0n){x/=2n;n++}return n}
 const mod=1n<<BigInt(L+1);
 for(let z=1n;z<mod;z+=2n){let n=z+mod,word=[],S=0,ok=true;
  for(let i=0;i<r;i++){let m=val2(n+c),q=(n+c)>>BigInt(m),num=a**BigInt(m)*q-c,w=val2(num);S+=m+w;if(S>L){ok=false;break}
   let y=num>>BigInt(w),x=n;
   for(let j=0;j<m;j++){let v=a*x+(a-2n)*c;x=v>>BigInt(val2(v))}
   if(x!==y)bad++;word.push(m,w);n=y;
  }if(ok){total++;let k=word.join(",");counts.set(k,(counts.get(k)||0)+1)}
 }
 function choose(n,k){let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x}
 let expect=0;for(let s=2*r;s<=L;s++)expect+=choose(s-1,2*r-1)*2**(L-s);
 for(let [k,v] of counts){let s=k.split(",").reduce((x,y)=>x+Number(y),0);if(v!==2**(L-s))bad++}
 console.assert(!bad&&total===expect);return {a:String(a),c:String(c),L,r,total,expect,types:counts.size,bad}
}
for(let a of [3n,5n,7n])for(let c of [-1n,1n])for(let r of [1,2,3])console.log(check(a,c,12,r));
```

## 6. Archive crosswalk and next targets

- [September Collatz implication atlas and Mahler adjacent-supercritical block pair](https://github.com/eliottcassidy2000/math/commit/376635b799334ee085451ae1dbaa947eca769306): geometric slope is not a substitute for an actual positive integer address.
- [September valuation-word poset / geometric Gauss-sum audit](https://github.com/eliottcassidy2000/math/commit/7d59c60648c541cb4ca2d86635f25a916eb1844c): probability of long no-descent words is an asymptotic model, while exact finite cylinders and offset bounds certify finite statements.
- [3–5–15 Moore interpolation law](https://github.com/eliottcassidy2000/math/commit/c7deb62c1db4b68bd3d16a2d3552d5103dc0429a): the 3 to 5 transition now has a separate arithmetic mechanism, mean log slope sign, and an entropy count; not a graph isomorphism claim.
- [Abstract-structures: same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) should keep both multiplicative and additive receipts. A similar exact-cylinder / entropy-code distinction applies to marked tournament extensions and Gilbreath finite proof certificates, but requires an actual transfer of the source data.

Next: optimize the formal cylinder certificate using the remaining exceptional address structure; explore renewal deviations in the two-register process instead of a false global capacity inequality.
