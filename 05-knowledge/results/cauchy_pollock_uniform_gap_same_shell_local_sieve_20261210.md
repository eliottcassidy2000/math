# The fixed-total Pollock moment sieve cannot block 38 consecutive shells on its core progression

Fix the ordinary tetrahedral index total Σx_i=5(M−1). In balanced offsets the target excess is n=MA+B, where A=Σz_i²/2 and B=Σz_i³/6 on Σz_i=0. Say an integer shell label A passes the local sieve if the **same pair** (A,n−MA) lies in the joint image over every Z_p.

**Theorem.** For every pair of integers M,n, there is a residue A₀ modulo 36 such that every 38 consecutive members of A₀+36Z contain a shell passing the entire local sieve. In particular every interval of 1,368 consecutive integer shell labels meets the sieve. The number 38 is best possible on a prescribed core progression satisfying the elementary 2/3 tests: there are valid M,n and such a progression on which 37 consecutive members all fail the actual joint local image. This does not assert that 1,368 is the optimal unrestricted gap across all core progressions.

A growing-radix analogy in the seminar is useful here: keep the relation on the occupied cells rather than just the marginal counts. Each prime sees the **line** B=n−MA, not two independently chosen moment residues. The proof uses the full projected forbidden-mask families at 7 and 11, not just their sizes.

## A universally available core progression

At 2 use the [two-odd-coordinate branch](https://github.com/eliottcassidy2000/math/commit/d44f7e9ed037da838d850ac1b729bc27da001928): A odd with B≡(A−1)/2 mod 2. On the line it is satisfied by A≡1+2(n−M) mod 4.

At 3 use the [complete ternary chart](https://github.com/eliottcassidy2000/math/commit/cb14c141da46d9e51135bff4fda839282a5ed645). There is always a primitive choice of A mod 9:
- If 3∤Mn, choose the unit A=n/M mod 3 so B=0 mod 3.
- If 3|M,n, any unit A works.
- If 3|M but 3∤n, choose the sign in 2(n−MA)=±(A−5) mod 9 to force A=0 mod 3. The coefficient of A is a unit and there is exactly one sign compatible with that class.
- If 3∤M but 3|n, choose A=1 mod 3 via n−MA≡ε mod 9, with ε∈{1,−1} chosen to equal −M mod 3; at this A the other primitive band applies.

Combine those choices by CRT modulo 36. Their exact residue values may depend on the line, but all further clocks are coprime to 36.

## Forbidden masks in 38 consecutive steps

Parameterize the chosen interval by A=a+36t, t=0,…,37, with a on that core progression. The [odd-prime image classification](https://github.com/eliottcassidy2000/math/commit/b757a5c238203b0c91adb24fc1b1a3b4467ec6bb) leaves only seven primes to inspect. Use the following sufficient avoidance:
- For 5,13,19,23,47, simply forbid A≡0 mod p, i.e. one t residue per prime. All shells outside that single residue lift at that prime. This deliberately discards some shells that could also lift inside it.
- At 7 discard exactly the eight missing pairs (A∈{0,3,5,6}, B∈{2,5}) and the recursive origin (0,0). For all a,M,n mod 7 compute the t-mask of those failures. Every such mask is contained in one of seven maximal masks, each of size four.
- At 11 discard exactly the pairs A≠0 and B²=3A³. All projected line masks are contained in one of 55 maximal masks, each of size three.

The last two precise claims follow from exhaustive prime-field evaluation (343 and 1,331 triples, respectively), with inclusion-maximal masks kept by bit operations. The remaining finite covering certificate is particularly small. Choose one mask each at 7,11,5: only 7·55·5=1,925 cases. Let U be the uncovered t set. For each p=13,19,23,47, count its largest residue fiber on U. Only **eight** cases have sum of these maxima at least |U| for t=0,…,37. For those eight cases, branch on choosing one nonempty residue fiber of U at each remaining prime. No branch covers U. The standalone replay below verifies both the pruning bound and all those short branches. The restriction to nonempty fibers loses no covers: an empty choice can be replaced by a nonempty one with no harm, and an already empty U is terminal.

## A sharp lower example on one chosen progression

At 7 take (a,M,n)=(2,0,2) modulo 7, excluding t={1,3,4,5} mod 7. At 11 take (a,M,n)=(9,3,8) modulo 11, excluding t={0,1,2} mod 11. At 5 take n=1, M=0 and a=−36 mod 5, so t=1 mod 5 is forbidden. These three masks leave {7,9,14,20,27,28,30} in t=0,…,36. The remaining four masks cover this set using t≡1 mod 13, t≡9 mod 19, t≡7 mod 23, and t≡20 mod 47.

All these masks can be made **actual** obstructions, not merely conservative exclusions. At 13 use n=2,M=0 and place A=0 at the required residue. At 19,23,47 use n=0,M=0 modulo p, and place A=0 at the selected residue mod p. Choose the lift of a modulo p² to make A nonzero mod p² for every marked t in the 37-term window; there are fewer than p such t and each forbids at most one lift. These targets hit the recursive origin but fail its required quadratic division. Impose n≡M≡0 mod 6, a≡1 mod 36 so the whole progression passes its 2/3 core tests, and combine the separate choices of a,M,n by CRT. Thus all 37 positions really fail some local test. There may still be valid labels outside this chosen progression in the same interval.

## A concrete real-window consequence

Let R=n/M with M>0. A sufficient range where the joint all-prime sieve no longer excludes **any** scalar target is

    (684√10 M)^(2/3)+684 ≤ R ≤ (M−1)^2/2−684.

Indeed every A in the real interval [R−684,R+684] has |B|=|n−MA|≤684M≤A^(3/2)/√10 and √(2A)≤M−1. The [real fixed-A envelope](https://github.com/eliottcassidy2000/math/blob/6b0deef8c6ef567b0522c73a4ddca3cf994c8a61/05-knowledge/results/cauchy_pollock_all_prime_balanced_shell_sieve_20261210.md) then gives a real witness with x_i≥0. The interval contains at least 1,368 consecutive integers, hence a positive member of the local sieve from the theorem. In excess units the lower cut is about 167.252 M^(5/3)+684M. The bound is not optimized across the full core, but it sharply limits what the known same-shell local conditions can achieve by themselves beyond the first [overlapping-shell regime](https://github.com/eliottcassidy2000/math/blob/e4c9dae09166646f1f9b83953624ee4ef6643e99/05-knowledge/results/cauchy_pollock_adjacent_shell_overlap_20261210.md). Real-plus-local feasibility is still not an integer representation.

## Archive draws and replay

- [July residue-liar gap theorem](https://github.com/eliottcassidy2000/math/commit/2c1331cdd5339a3c1d5ef404b6ab60bf95465c32) suggested expressing a uniform gap as an exact finite residue-pattern certificate rather than a density heuristic.
- [October Farey sweep for rotation orders](https://github.com/eliottcassidy2000/math/commit/577bcd841990127dbf46f0bec1bb0294468ed8dd) suggested first freezing the small address and exploring only the residual change points. Here only eight residual sets survive the fiber-cap test.
- [November arc-bank nearest-cube census](https://github.com/eliottcassidy2000/math/commit/4c93f005462fb3d26429220b3b2867d029c061da) emphasized separating a failure of a chosen bank from the absence of all realizations. The sharp lower example here likewise concerns a chosen progression, not the unrestricted scalar sieve.

```js
const mod=(a,p)=>(a%p+p)%p;
function bins(p){
 const found=new Set();
 for(let a=0;a<p;a++)for(let m=0;m<p;m++)for(let n=0;n<p;n++){
  let mask=0;
  for(let t=0;t<p;t++){
   const A=mod(a+36*t,p),B=mod(n-m*A,p);
   const bad=p===7 ? (A===0&&B===0)||([0,3,5,6].includes(A)&&[2,5].includes(B))
                    : A!==0&&mod(B*B-3*A*A*A,p)===0;
   if(bad)mask|=1<<t;
  }
  found.add(mask);
 }
 return [...found].filter(x=>![...found].some(y=>x!==y&&(x&y)===x));
}
const S=bins(7),T=bins(11),P=[13,19,23,47];
if(S.length!==7||T.length!==55)throw Error("maximal mask count");
function after(L,s,t,r){
 return Array.from({length:L},(_,i)=>i)
   .filter(i=>!(s>>(i%7)&1)&&!(t>>(i%11)&1)&&i%5!==r);
}
function canCover(U,j){
 if(!U.length)return true;
 if(j===P.length)return false;
 const p=P[j],res=new Set(U.map(x=>x%p));
 return [...res].some(r=>canCover(U.filter(x=>x%p!==r),j+1));
}
let survivors=0;
for(const s of S)for(const t of T)for(let r=0;r<5;r++){
 const U=after(38,s,t,r);
 const cap=P.reduce((h,p)=>h+Math.max(0,...[...new Set(U.map(x=>x%p))]
   .map(z=>U.filter(x=>x%p===z).length)),0);
 if(cap<U.length)continue;
 survivors++;
 if(canCover(U,0))throw Error([s,t,r,U]);
}
if(survivors!==8)throw Error(survivors);
if(!S.includes(58)||!T.includes(7))throw Error("lower witness masks");
const W=after(37,58,7,1),R=[1,9,7,20];
if(W.some(i=>!P.some((p,j)=>i%p===R[j])))throw Error(W);
console.log([S.length,T.length,survivors,W]);
```
