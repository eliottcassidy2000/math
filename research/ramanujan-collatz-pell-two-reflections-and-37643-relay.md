# The 37643 digit: two folded reads beat the first unfolded prime

Continue the actual shared-seed, length-32 square-join family and the [37643 anchor](https://github.com/eliottcassidy2000/math/blob/7d53e973eb77458ab20055018517c91f0e9199a6/research/collatz-pell-37643-first-live-3137-digit.md). Put q=37643. After fixing the branch and the earlier coarse anchor cells, the first fine digit at q is an invertible affine function of e mod q. The least good single prime that reads this digit for **all** such phases is **3162011**. Before it, the pair **225859 and 752861** reads the digit jointly even though each prime folds it separately. Moreover, **752861 alone distinguishes the two branches**, including on the [29/523 blind cell](https://github.com/eliottcassidy2000/math/blob/b9917f1092c181c13581267cfef5e7da1ef21f86/research/heraclitus_collatz_pell_523_29_branch_blind_spot_all_precisions.md). No change to either of the actual first meetings is involved.

## The collision rule

Use norm-30 coordinates t=sU^e with s=6+√6 and U=5+2√6. The seed is an affine function of X², where X=(t+conj(t))/2, with unit slope at all the primes listed here. If two reads agree then t' equals t, −t, conj(t), or −conj(t): the norm fixes the square of the other coordinate. In the norm-one group modulo sign set d=ord(U modulo ±1) and r=s²/30. Hence either e'=e mod d, or rU^(e+e')=±1. The latter occurs precisely when the conjugation center c exists, and then means e+e'=c mod d. Conversely either congruence identifies the reads. This is valid in both the split and nonsplit quadratic algebras; handle only good odd primes outside the fixed denominators and the norm.

At 37643 itself the signed order is 6274 and the digit period mod sign is 3137. The return at precision q² is U^6274=1+1220084916√6, with the off-diagonal term divisible by q exactly once. Both coordinates are units: a zero coordinate would make conjugation agree with one of the signs, contrary to the coset test at this prime. Thus the first fine digit is affine in (e−e0)/6274 with nonzero slope on each coarse exponent cell. All its values can be reached because the already fixed coarse and rung phase factors are coprime to q.

| Prime | ord(U) | d | reflection c mod d |
|---|---:|---:|---:|
| 225859 | 75286 | 37643 | 30179 |
| 752861 | 752860 | 376430 | 204744 |
| 2032721 | 2032722 | 1016361 | 427166 |
| 3162011 | 790503 | 790503 | none |

An injective q-digit read needs the Pell order to be divisible by q, so the prime must be ±1 mod q. The only additional prime candidates below 3162011 are 150571, 1054003, 1581007, 1806863, 2108009, 2333867 and 3011441. In each case its norm group has the other sign and its order cannot carry q. The first three rows of the table actually fold within the allowed coarse cells. The shared phase constraints fix a progression whose gcd with d is respectively 1, 2, and 3: the branch and the old 41, 523, 3137, 37643 anchors, together with the original rung guards, do not fix a residue mod 5 or mod 9. In the second row c is even. In the third row both allowed branches have e≡1 mod 3 and c≡2 mod 3. Hence the reflection preserves the allowed coset in each table row and identifies distinct q digits. Fixed points account for just one q digit in a folded coset. In the last row r^(2d)=−1, ruling out both reflection signs. Its d=3·7·q, so the old branch phase mod 3 and the 41 phase mod 7 already pay for the two other factors. The new prime adds exactly q choices and not 21q.

For the two-prime shortcut, a collision of different digits needs both reflections. But the two centers reduce mod q to different values, 30179 and 16529. Therefore the intersection has no collision of distinct q digits. If only one of those two reads is allowed, there are collisions; these are two genuinely complementary observations. Finally, at 752861 the period d and the center c are both even. Either possible collision preserves exponent parity, so the two branch images are disjoint even without any preceding reads. This resolves the blind cell named above without using more digits of the original blind boards.

The October [reciprocal/Lucas clock session](https://github.com/eliottcassidy2000/math/blob/2ea0220b4d248e855358a60af07ecea3489bceb8/05-knowledge/results/reciprocal_lucas_carriers_20261028/README.md) combined increment-closed divisor observers by lcm. The relay extends that mechanism with a second piece of data, the center of the lost reflection. An lcm of periods alone cannot tell whether two folds undo each other. For the classical Lucas formulation see [Voutier's primitive-divisor paper, §1](https://arxiv.org/pdf/1211.3108): the Lucas term for the pair U,U⁻¹ vanishes precisely on the order of U² at a good prime. A prime of rank q only furnishes a candidate relay. It does not exclude the reflection or certify a regular p-adic derivative.

## Exact replay (Node.js)

```js

const mod=(a,p)=>(a%p+p)%p, U=[5n,2n], seed=[6n,1n];
function mul(a,b,p){return [mod(a[0]*b[0]+6n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)]}
function pw(n,p){let a=[1n,0n],b=U;for(;n;n>>=1n,b=mul(b,b,p))if(n&1n)a=mul(a,b,p);return a;}
function sp(a,n,p){let b=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)b=b*a%p;return b;}
function isp(p){for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;return p>1n;}

const assert=(t,message)=>{if(!t)throw Error(message);};
const key=a=>a.join(",");
const one="1,0", q=37643n;
const expected=[
 [150571n,0n],[225859n,75286n],[752861n,752860n],[1054003n,0n],
 [1581007n,0n],[1806863n,0n],[2032721n,2032722n],
 [2108009n,0n],[2333867n,0n],[3011441n,0n],[3162011n,790503n]
];
function ord(p,m){
 let n=m,v=m;
 for(let f=2n;f*f<=v;f++)if(v%f===0n){
   while(v%f===0n)v/=f;
   while(n%f===0n&&key(pw(n/f,p))===one)n/=f;
 }
 if(v>1n)while(n%v===0n&&key(pw(n/v,p))===one)n/=v;
 return n;
}
let count=0;
for(let k=2n;k*q-1n<=3162011n;k+=2n)for(const p of [k*q-1n,k*q+1n]){
 if(p>3162011n||!isp(p))continue;
 const m=p-(sp(6n,(p-1n)/2n,p)===1n?1n:-1n);
 const n=m%q?0n:ord(p,m);
 assert(p===expected[count][0]&&n===expected[count++][1],"prior candidates");
}
assert(count===expected.length,"list exhaustion");
const scalar=(z,p)=>mod(z,p);
function tor(a,n,p){let b=[1n,0n];for(;n;n>>=1n,a=mul(a,a,p))if(n&1n)b=mul(b,a,p);return b;}
function ratio(p){return mul(seed,seed,p).map(x=>x*sp(30n,p-2n,p)%p);}
for(const [p,n,d,c] of [
 [225859n,75286n,37643n,30179n],
 [752861n,752860n,376430n,204744n],
 [2032721n,2032722n,1016361n,427166n]]){
  assert(n===2n*d&&key(pw(d,p))===key([p-1n,0n]),"signed period");
  assert(key(mul(ratio(p),pw(c,p),p))===key([p-1n,0n]),"reflection center");
}
for(const [p,n] of [[37643n,6274n],[3162011n,790503n]]){
 assert(key(tor(ratio(p),2n*n,p))!==one,"reflection outside signed orbit");
}
assert(key(pw(6274n,q*q))==="1,1220084916"&&1220084916n%q===0n&&1220084916n%(q*q)!==0n,"regular return");
assert(30179n%q!==204744n%q,"different folded centers");
assert(204744n%2n===0n&&376430n%2n===0n,"parity survives");
assert(427166n%3n===2n&&1016361n%3n===0n,"reflection preserves e=1 mod 3");
console.log("relay orders, folded centers and parity certificates verified");

```

## Higher precision does not replace the second read

This differs from using [two shifted reads at the same prime](https://github.com/eliottcassidy2000/math/blob/5bbdeda50ceeb9bfbbaec2b36522a879b06da6c1/research/collatz-pell-225859-first-folded-relay-two-marked-reads.md). In fact one **unshifted** read fails at every finite precision at either folded prime. If the mod-sign period is d and U^d is regular, then at precision p^a the period is d p^(a−1) and the center c has a unique lift mod that period. This follows by writing the signed return at p² as 1+λ p√6 with λ nonzero. At each step adding a multiple of the previous period translates the next off-diagonal digit by a unit; the norm makes the real part uniquely follow once the sign is fixed. Thus the two lifted centers preserve their distinct residues mod 37643 at all precisions. At 752861, the lifted center also stays even, so the branch separation persists.

At p² the lifted centers for 225859 and 752861 are **6443533061** and **74203592064**. These are checked by r U^center = −1 mod p². Their signed-return coefficients λ are 8649 and 687708, both nonzero. Algebraically this gives arbitrary-precision collisions inside each read, while the combined finite reads already separate the target digit.

## Sharp ceiling for correcting one wrong unshifted read

A separate consequence is an exact fault budget for the 37643 digit. A read is the raw B modulo one prime power of chosen finite precision, each chosen prime is read at most once, and at most one whole reported residue is wrong. The bank is fixed before the answers. The surrounding coarse branch/anchor cell is known.

The four primes 225859, 752861, 2032721 and 3162011 correct one wrong answer already at precision one. For different target digits, at most one of the first three reads can agree: their reflection centers reduced mod 37643 are 30179, 16529 and 13093, pairwise unequal. The fourth always distinguishes different digits. Hence any two answers representing different digits differ in at least three coordinates; decode to the unique digit whose set of possible full words is within distance one. Same-digit states need not be separated.

The ceiling **3162011** is sharp in this fixed-bank model, even if all smaller primes may be read and any finite precision is allowed. Below it only the three folded primes carry 37643 in their extended periods (a higher precision adds powers of the read's own prime). Freeze the periods not carrying 37643 by putting both exponents in the same suitable class modulo their lcm. More explicitly choose two exponents distinct mod 37643, summing to the lifted reflection center at 225859 modulo its extended signed period. They can be identical on all factors other than 37643: at any shared factor 225859^a the common class is half the lifted center, and 2 is invertible there. It is compatible with the earlier coarse constraints, whose periods have no factor 225859. The target prime 37643 itself is treated as part of the known coarse guard only: reading B at 37643 to finer precision would expose the target directly, and is excluded from the relay bank. All other fixed periods contain no 37643 unless they are one of the three named folds. CRT and a sufficiently large representative put both exponents back on the actual rung with both first meetings. The 225859 read agrees, so their full bank words differ in at most two places. A received word can be one error from each, proving the lower bound. If that folded read is omitted, add it at the lowest precision: failure for a superset is failure for the smaller bank.

This fault budget is for the digit only, not for jointly correcting the branch bit, and does not allow rereading a faulted prime or reading shifted exponents.

## Recovering both branch and digit under one wrong report

At the same prime ceiling, **six** fixed distinct-prime reads are necessary and sufficient to correct one wrong report if the target is (branch, digit), on the critical 41 / central 523 blind cell. Use the four digit reads plus B mod 5 and B mod 7. On the two branches, the raw pairs at 5 and 7 are (1,5) and (2,2), as in the [branch clock classification](https://github.com/eliottcassidy2000/math/blob/f49224d12705192af0ac3dec15fea8ed0a48ca9a/research/collatz-sharp32-pell-clock-branch-and-shared-seven-phase.md). The read at 752861 already separates the branches. Any cross-branch words therefore differ at least three times; any distinct digits differ at least three times by the previous argument. Thus nearest-word decoding recovers both outputs.

For necessity four distinct digit-active primes must be present, even when the branch is fixed. If at most three are used and one is folded, a nontrivial reflection in that read with every digit-inactive read frozen gives distance at most two. Here a fold can always be realized on some refinement of the coarse cell. At 752861 the reflection constraint modulo the non-target part 10 of d is solvable with each rung branch's prescribed parity. The extra factor 5 is free before further reads. At 2032721 the analogous factor is 27, with center mod 3 equal to 2 and both branches e≡1 mod 3. The free higher powers of 3 permit the required midpoint. At higher read precision those signed returns are regular, so the center constraint at the new odd prime power also has a midpoint. If none of the digit-active reads is folded, there is at most one at this ceiling. Once all four are chosen, three of the four have **odd signed periods**: 225859, 2032721 and 3162011. Their periods stay odd at every finite precision. Choose opposite-branch exponents agreeing modulo all three of these extended periods and with the same old anchors. This is possible by CRT: the original rung's same odd phases can be imposed on both branches, and the critical/central old cells agree at the odd factors 7 and 29. At 3137 and 37643, the signed periods for the already fixed coarse cells are odd (523 and 3137). Thus only the fourth read, at 752861, and any one additional read could disagree in a bank of five. Distance at most two again prevents one-error correction. Both seeds in this lower bound are genuine, by taking sufficiently large exponents in their respective classes.
