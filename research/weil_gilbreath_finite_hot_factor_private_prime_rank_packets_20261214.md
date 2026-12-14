# A genuine prime packet can keep every named trial hot for any fixed audit depth

The [fixed physical factor-bank obstruction](https://github.com/eliottcassidy2000/math/blob/3a9ae16617a50e873bdd3b6057bb8bad22abc7ad/research/heraclitus_gilbreath_fixed_physical_factor_bank_density_20261214.md) and [Hardy's consecutive-rank packet](https://github.com/eliottcassidy2000/math/blob/69b145a8770ab55e3a4d19f28fa496f1057563dc/research/hardy_gilbreath_factor_bank_rank_corridors_20261214.md) leave the marked trial outside the fold. One can keep **arbitrarily long initial traces of the actual right-edge fold** hot at the same time. The audit depth is fixed before the primes are chosen. We do not identify the unpaid set after the full suffix, and there is no statement about a verifier reading the entire older prime history.

## Quantified result

Fix a nonempty finite set A of positive half-gap addresses with {0} union 2A admissible, a positive integer right-edge depth d, a number R of neighboring launch ranks on each side, a temperature threshold U>0 in half-height units, a modulus V≥1, finite odd-label padding H≥0 (physical 2H), and a finite cache of nonzero integer labels. Optionally designate an on/off status for each address. There are at least c X/(log X)^k distinct central prime launches in every sufficiently large dyadic interval [X,2X], with fixed c>0 and k depending on these parameters, having the following properties.

* A genuine bounded-span block of at least d+2R+2 consecutive primes supplies the central launch and its R neighbors on both sides, each with d older primes and its next prime inside the block. All old gaps inside the block are multiples of 2V.
* At each of these launches P every trial P+2a is strictly before the true next prime and is composite. If an address is off, its trial is coprime to the fixed cache and has no nontrivial factor in common with a distinct odd label in the whole block plus its fixed padding. If an address is on, the targets at that address at different launches have gcd exactly one designated prime q_a. The gcd with any different named address is one. No positive-power magnitude claim for q_a is needed; each fixed padding can be arbitrarily large.
* Let D_t be the half-height of the old depth-t right edge ending at P (using its actual preceding t prime labels). For the trial half-gap a put Y_0=a, Y_t=|Y_(t−1)−D_t|. At every one of the specified launches and addresses, **Y_t>U for every 1≤t≤d**. All relevant comparisons of strictly increasing old-prime subwindows are strict. Since D_t is divisible by V, also Y_t≡±a mod V throughout the audit.

In particular all choices of a selector whose admissible menu is A can be made simultaneously hot and anchor-private up to any *specified fixed* depth and rank reach. No assertion is made about a selected final unpaid address when the cutoff itself grows with the prime or depends on the entire prefix.

## Separate shoots, then choose the actual cluster

Write m=d+2R+2 and take k large enough for m from [Maynard, Dense clusters in subsets, Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=3). Let B=max A. Choose distinct designated odd primes q_a>max(2B,k(1+|A|)) for the on addresses, outside the cache prime divisors. Choose an even scale D>2(U+B) divisible by 2V, by every prime ≤k(1+|A|), and by q_a² for each on address. (Any fixed integer larger than this real bound and satisfying the divisibilities works.) Pick an integer L>2^(m+2), and set potential prime offsets b_j=D L^j for j=0,…,k−1. Write W=b_(k−1)+2B+2H+1, larger than all pairwise differences relevant to the padded block. The inputs will be N+b_j, with a common moving translation N. Every subset of the b_j retains the domination inequalities below.

**CRT for the rank block.** At each prime ℓ≤W and each cache divisor, avoid all residues that make N+b_j or an off label N+b_j+2a zero. One may also avoid all on labels at every such ℓ except their designated q_a. For ℓ|D the shifts coincide and the admissible menu provides a phase. For ℓ ∤ D the prime exceeds k(1+|A|), so the finite set of forbidden residues cannot fill its classes. At each designated q_a instead impose N+2a≡q_a mod q_a². This makes the corresponding column exactly q_a-divisible, and all other named offsets and launch slots units there because q_a>2B. Give every remaining undesired even offset between the first and last potential prime slots a distinct private prime >W outside the cache and designated set, assigning N to make that one label divisible. Also give private factors to off labels beyond the last potential prime slot if needed. The on offsets already have proper factors at large N and are not assigned extra factors. Odd offsets give even labels because N is odd. All assignments are compatible by CRT and leave every potential launch a unit at every prime used. For any prime not used in the CRT the k affine prime forms are admissible, since that prime exceeds k or all b_j coincide modulo it. Thus the k forms on this one fixed progression form an admissible system.

Apply Maynard in a dyadic-size subinterval of the progression parameter chosen so all N+b_j lie in [X,2X]. The fixed progression modulus and offsets are eventually within Theorem 3.4's ranges. This produces ≫X/(log X)^k translations with at least m prime slots; the translation interval has length comparable to X with an implied constant depending on the fixed modulus. All primes between the first and last occupied slots must be among those slots, since other labels were forced composite. Take the first m occupied slots and choose its central index d+R, starting from zero. A prime launch can be counted from at most k translations. Every next-prime gap among occupied slots exceeds 2B. Hence all named labels are properly composite inside the actual gaps, with claimed gcd behavior: any extra common prime factor divides a nonzero difference ≤W, where all such factors were controlled. The closed-interval version also works with the old-proof [Banks–Freiberg–Turnage-Butterbaugh theorem](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/167/3/83188/consecutive-primes-in-tuples) for infinitude. It is the full private assignment, not an assumption of a prescribed prime subset, that gives the quantitative count.

**Finite hotness on every surviving subset.** The output of d' absolute differences with chosen signs has integer coefficients with l1 norm at most 2^d', sum zero when d'≥1, and both extreme coefficients of magnitude one because each extreme has one path. These properties hold even if a tie occurs at an intermediate step (one can take either sign at zero). For an old subwindow of the occupied prime labels, the translation N cancels and the remaining sum is D times an integer polynomial in L with distinct exponents. Its leading nonzero term dominates all smaller terms, since the sum of the coefficient magnitudes is at most 2^m<L. This makes every old comparison strict; equivalently one can show all usual forward differences positive by applying the same domination to their positive highest coefficient.

For the actual trial right edge, Y_t is half the depth-(t+1) output on the last t+1 old prime labels followed by P+2a. Combine the coefficient of this last label with the coefficient of its own launch P, leaving a constant term of magnitude 2a. At t≥1 the first position is a different old prime and has unit coefficient, so the remaining coefficient polynomial is **not zero**. Its full contribution is a nonzero integer multiple of D, irrespective of the selected signs and prime subset. Thus 2Y_t≥D−2a>2U, exactly on the true local triangle. There is no comparable bound for d growing independently of the chosen cluster or for the height at its unknown last fold.

## Actual finite control

The consecutive primes 4,137,347; 4,137,359; 4,137,389; 4,137,437; 4,137,449 realize one case with A={1}. The first four named targets have least factors 337,593,1231,307, all greater than 52, the maximum relevant half-distance inside this block plus the stated trial offset. At the fourth launch, the trial full-height right-edge receipts are 2,46,28,28, so Y_1,Y_2,Y_3=23,14,14; this fixture is a check of the combined arithmetic/local-temperature claim, not of strictness of every old comparison in the generic construction.

For A={1,3}, use primes 6,637,487; 6,637,571; 6,637,583. The named targets of the first two launches have least factors (67,859) and (647,71), all above 51. At the second launch the first half-height after the trial gap is 41 and 39 respectively. The replay below verifies both corridors by direct divisibility.

Archive moves: [private finite factor masks](https://github.com/eliottcassidy2000/abstract-structures/blob/a278bdb6fcf7136b3393e88535c95d1056bdbd1e/cards/marked-ray-escape/gilbreath-online-anchor-pay-or-clear.md) separate physical locality from actual compositeness; [strict inverse lift and source residues](https://github.com/eliottcassidy2000/abstract-structures/blob/b981f55b402cc4ecd40ed04b7b94a2f359dc8d43/abstract-concepts/strict-difference-lift-with-fixed-source-residues.md) separates prescribed synthetic signs from true prime labels; [four-read signed Lucas path extrema](https://github.com/eliottcassidy2000/abstract-structures/blob/0f9baf4762d26995e2493060a50bdbdc8025dd05/abstract-concepts/four-read-fold-rectangle-prime-packing.md) supplies the mark that survives merging the trial with its launch. The optional on/off construction follows the independent [programmable factor columns](https://github.com/eliottcassidy2000/math/blob/998d941f0f581f26ff4ea2f7907c12fdf23f06c8/research/gilbreath_factor_bank_programmable_columns_rule90_20261214.md) with lexicographically separated offsets, so it controls the finite hot trace in addition to the old Rule 90 coloring. It does not promise the identical numeric prime gaps across the different CRT progressions.

```js
const least=n=>{for(let a=2;a*a<=n;a++)if(n%a===0)return a;return n;};
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function replay(P,A,H,L,E){
 const row=[];for(let n=P[0];n<=P.at(-1);n++)if(least(n)===n)row.push(n);
 if(row.join()!==P.join()||P.slice(1).some((p,i)=>p-P[i]<=2*A.at(-1)))throw Error("consecutive");
 for(let i=0;i<P.length-1;i++)for(let j=0;j<A.length;j++){
  const n=P[i]+2*A[j];
  if(least(n)!==L[i][j]||least(n)<=H||least(n)>=n)throw Error("factor");
  for(let d=-H;d<=H;d++)if(d&&gcd(n,n+2*d)!==1)throw Error("sharing");
 }
 const p=P.at(-2);
 for(let j=0;j<A.length;j++){
  let w=P.slice(0,-1).concat(p+2*A[j]),Y=[];
  while(w.length>1){w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));Y.push(w.at(-1));}
  if(Y.join()!==E[j].join())throw Error("edge");
 }
}
replay([4137347,4137359,4137389,4137437,4137449],[1],52,[[337],[593],[1231],[307]],[[2,46,28,28]]);
replay([6637487,6637571,6637583],[1,3],51,[[67,859],[647,71]],[[2,82],[6,78]]);
console.log("both genuine-prime local hot fixtures passed");
```
