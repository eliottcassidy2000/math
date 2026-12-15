# Large-load tournament exact upgrades cost more than four per protected reply

Once the full mod-four report is trusted, a fixed exact bank must supply at least b distinguishing replies for each cut/converse pair. Let M(b) be the least bank size when the order may be chosen freely (large enough); the lower bound below holds at every order, even with repeated addresses, and the upper uses distinct addresses. Then
```
4b + Ω(sqrt(b)) ≤ M(b) ≤ 4b + O(b^(2/3)).
```
In particular M(b)/b tends to four, not five. The earlier [all-order small-load anticode bound](https://github.com/eliottcassidy2000/math/blob/6d413c2d5c98ea3ac5a237ae35a329f4b0dca0e0/research/tournament_mod4_exact_upgrade_one_erasure_all_orders_fourier.md) gives the **exact** first few prices (five, ten, fifteen) but a logarithmic-scale general obstruction. This one uses that each seam has Fourier degree four in the vertex labels.

## Uniform lower bound from degree four

For m chosen seams let f be the coverage count. For independent uniform vertex signs, f has mean m/4. Write Z=f−m/4 and σ²=E[Z²]. Each seam contributes its two weight-two duad characters and its weight-four union character with coefficient 1/4. The coefficients have the same sign, so Parseval gives σ²≥3m/16 even when characters repeat. The [Bonami inequality](https://www.cs.cmu.edu/~odonnell/papers/Analysis-of-Boolean-Functions-by-Ryan-ODonnell.pdf#page=247) gives ||Z||₄≤9σ for this degree-four polynomial. Interpolation between L¹ and L⁴ yields
```
E|Z| ≥ ||Z||₂³/||Z||₄² ≥ σ/81.
```
The positive and negative masses of a mean-zero real variable agree, so some cut has Z≤−σ/162. Thus f≥b everywhere forces
```
m−4b ≥ 4σ/162 ≥ sqrt(3m)/162 ≥ sqrt(12b)/162.
```
The essential ingredient is a one-sided fluctuation: a lower bound on the *variance alone* could miss it if there were rare very large positive deviations.

## Sampling distinct seams gives the upper bound

Take n=ceil(b^(1/3))+6 and choose m=ceil(4b+32 b^(2/3)) distinct seams uniformly without replacement from the 3 binom(n,4) possible locations. The latter is larger than m for sufficiently large b. For any fixed coloring, a uniformly chosen duad is monochromatic with probability at least 1/2−1/(2(n−1)), attained at as balanced a coloring as possible (rounded upward for odd n). Conditional on the first duad being monochromatic, apply the same bound to the remaining n−2 vertices. Thus one uniform seam covers with probability ≥1/4−1/(2(n−3)), uniformly over cuts.

For sufficiently large b (e.g. b≥32^3), m≤5b+1 and n−3≥b^(1/3), so the mean coverage is at least b+5b^(2/3). [Hoeffding's sampling-without-replacement bound](https://doi.org/10.1080/01621459.1963.10500830) makes each fixed cut's failure probability at most exp(−2·25 b^(4/3)/m). The union bound over at most 2^n cuts is <1 for all sufficiently large b. Hence such a bank exists on O(b^(1/3)) labels, and embeds unchanged in any larger board. The argument is an existence bound, not a sharp finite construction; no mod-four replies are counted or corrupted.

The [four-character exact seam audit](https://github.com/eliottcassidy2000/math/blob/662e7733223ab1826bb4468fe26d71473f6a6e08/research/tournament_mod4_seams_exact_binary_fibers_and_one_integer_read_20261215.md) supplies the polynomial, the [anticode Singer archive](https://github.com/eliottcassidy2000/math/blob/59534f504b8444c49df8feb3d8ad69405f6bc9e1/research/ramanujan_project11_singer_bank_antigriesmer_punctures_20261215.md) distinguishes worst-case coverage from total cardinality, and the [tournament vote archive](https://github.com/eliottcassidy2000/math/blob/e0d07ab7d54bbbcb884f38d9a74421beccfcf058/07-reflections/fkn-arrow-and-the-tournament-as-a-vote.md) suggested applying low-degree Boolean structure to a tournament read. Closing the square-root versus two-thirds-power gap remains open here.

## Deterministic upper construction: round-robin matching bank

The [independent large-load density calculation](https://github.com/eliottcassidy2000/math/blob/da840bb7af83346660c71a1f1243a904d1854d8d/research/weil_tournament_exact_seam_upgrades_large_fault_density.md) also obtains the sampling upper bound. The same order of error can be attained without sampling, by a round-robin construction.

Take n=2q vertices written as ∞ together with Z/(2q−1). At date j, pair ∞ with j and j−a with j+a for 1≤a≤q−1. These 2q−1 matchings partition all duads: a finite edge has a unique midpoint mod 2q−1 and a unique unsigned separation. In each date, read every seam obtained by choosing two of its q disjoint duads. All read addresses are distinct, and the bank size is m_q=(2q−1)binom(q,2).

For a cut with smaller side t, let a_j be the number of monochromatic duads at date j. In that date exactly binom(a_j,2) queries distinguish the collision. Because the matchings partition the edges,
```
sum_j a_j = q(2q−1)−t(2q−t) ≥ q(q−1).
```
Cauchy–Schwarz (or Jensen) and q(q−1)/(2q−1)≥(q−1)/2 give
```
sum_j binom(a_j,2) ≥ (2q−1)(q−1)(q−3)/8
                  = m_q/4 − O(q²).
```
For requested b take the least q≥3 for which this explicit lower bound reaches b. Consecutive bounds differ by O(q²), so m_q=4b+O(b^(2/3)). This provides a named bank, not merely existence.

A finite improvement respects the parity of each date: the number of crossing duads in a perfect matching is congruent to t, so every a_j≡q−t mod 2. For each t the sharp convex lower envelope on those allowed integers interpolates binom(a,2) between successive a's of that parity. Minimize this envelope over t; no query search is required. Direct replay of the displayed schedule gives (n,bank size,minimum cut coverage) equal to (6,15,3), (8,42,6), (10,90,14), (12,165,30), (14,273,53), (16,420,84), and (18,612,124). The parity-envelope lower bounds are respectively 3,6,14,30,53,80,120. This ties the Petersen small bank to an explicit higher-order matching schedule. It does not show these banks are optimal.

```js
console.log((()=>{
const C2=x=>x*(x-1)/2;
function Q(q){
 const n=2*q,K=n-1,R=Array.from({length:K},(_,j)=>[[K,j],...Array.from({length:q-1},(_,a)=>[(j+a+1)%K,(j+K-a-1)%K])]);
 let min=1e99,example=null;
 for(let s=0;s<2**(n-1);s++){
   let f=0,marks=[];for(let M of R){let a=M.reduce((c,[u,v])=>c+ +((s>>u&1)===(s>>v&1)),0);f+=C2(a);marks.push(a);}
   if(f<min){min=f;example={s,marks};}
 }
 function L(t){const Y=q*K-t*(n-t),a=Math.floor(Y/K),r=Y-K*a;
 const mod=(q-t)&1,b=(a&1)===mod?a:a-1;
 return K*C2(b)+(Y-K*b)*(2*b+1)/2;
 }
 return {n,m:K*C2(q),min,lower:Math.min(...Array.from({length:q+1},(_,i)=>L(i))),example};
}
return [3,4,5,6,7,8,9].map(Q);
})());
```
