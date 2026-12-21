# One missing cell: exact wheel filter for the unit-shift defect family

This extends [Euler's five-site examples](https://github.com/eliottcassidy2000/math/blob/d213fa931996a79930d81828118a647732b6a8a1/research/euler-gilbreath-unequal-shores-full-grid-and-five-site-defects.md) to arbitrary width, and separates the arithmetic tensor shape from the prime wheel. We treat the unit-shift family, not all possible column separations.

## The two-column shape

For k>=3 set N=2k-1 and choose j=2a+1, 0<=a<=k-2. Put
```
A = {0,2,...,j-1} union {j,j+2,...,N-2}.
```
The tensor columns A and A+1 cover [0,N-1] and overlap at just j. This is the all-width domino extension: pairs cover the line from the left up to j, and from the right back to j. The only choice is which copy of j to keep. Encode this by b_i in {0,1}, with b_i=i mod 2 for i<j, b_i=1-(i mod 2) for i>j, and b_j=u independently. For a half-offset tape x_i=si+e*b_i (e=+1 or -1, s>=2), the two slopes are s and s+e, because x_i=(s+e)i-e*(i-b_i). Both shores are used and the slope s+e uses k residual levels. On the strip, b has exactly one repeated adjacent bit, starting at r=j-1+u. The absolute second difference is 2 everywhere except at indices r-1 and r, where it is 1, restricting indices to the actual array. Consequently the literal third row has ones exactly at indices r-2 and r lying in [0,N-4]. At an end there is one mark; in the interior there are two marks separated by one zero. The 2k-2 choices are distinct as residual tapes. Their literal third rows are all nonzero, and distinct for k>=4; at k=3 the four tapes give the two words 10 and 01.

## Exact local wheel for the literal tape

Write p_i=P+2(si+e*b_i), with P odd. For an odd prime ell let I_h be the indices of color h reduced modulo ell, and let C_h be their complement in F_ell.

* If s=0 modulo ell the prime offsets take at most two classes, so ell is not an obstruction.
* If s is nonzero modulo ell, the allowed half-offset residues missing from the marked set are exactly
  `s*C_0 intersect (s*C_1+e)`.
  In particular a starting class exists iff `e/s in C_0-C_1`. The size of the intersection counts the possible starting classes, because doubling and changing sign are bijections modulo ell.

This is the precise information that the literal third row forgets: it remembers where the seam is, but not the slope, and the inverse slope is what the wheel tests. Primes ell>N cannot obstruct a family of N distinct linear forms.

The early even run in color zero and late even run in color one have a+1 and k-a-1 consecutive step-two positions respectively. Thus every odd prime ell<=max(a+1,k-a-1) must divide s if all marked primes exceed ell. The modulus is an actual primorial constraint on the common slope, not a scale change in the third row.

At the leftmost seam j=1 this forces every odd prime below k. If k itself is an odd prime, color one contains indices 2,4,...,2k-2 (and optionally 1, a duplicate mod k), hence its complement is {0}. Color zero has complement {-1} if u=0 and {-1,1} if u=1. Thus at the next prime k the exact surviving slope classes are 0 or -e for u=0, and 0 or ±e for u=1. This is a boundary effect that distinguishes the two choices of the overlaps.

For each fixed seam, taking s divisible by all odd primes up to N makes the marked forms admissible. For each missing odd position pick a different guard prime larger than both the total span and N, and require divisibility there by CRT. The marked offsets are distinct from each hole modulo its guard. After substituting the resulting progression for P the marked forms are still jointly admissible (at the guards they are nonzero constants, and at other primes the substitution is invertible). Dickson's conjecture would give actual consecutive-prime witnesses at every width. This is conditional, not evidence of the wall at 2.

## Finite prime checks

A central seven-site example with two third-row ones is the consecutive-prime block (53,59,61,67,71,73,79). Here s=2, e=1, j=3, u=1; the absolute second row of half-offsets is (2,2,1,1,2), and the literal third row is 0101. The other orientation is realized at (1601,1607,1609,1613,1619,1621,1627) with j=3,u=0; its third row is 1010. Direct trial division of every odd position verifies both blocks. **Correction:** The earlier no-hit claim through 200,000,000 was wrong: the original scan kept eight primes in a buffer used for a nine-prime test. [Euclid](https://github.com/eliottcassidy2000/math/blob/75dabd332df996e2f8d51d926617a67e14be6a65/research/euclid-gilbreath-unequal-two-shore-unit-seam-dipoles.md) and [Gauss](https://github.com/eliottcassidy2000/math/blob/ee1919938729a78c6f69ef22569166036adf6eb7/research/gauss-gilbreath-two-column-graded-defect-source.md) supplied the block (23631253,23631263,23631277,23631287,23631301,23631313,23631323,23631337,23631347). I verified every integer in that interval by trial division. Its parameters are j=5, u=0, s=6, e=-1; the literal row is 001010. The repaired census contains exactly six matching windows with both endpoints at most 200,000,000. Each interval was independently trial-divided (438 integer positions in all). The proof of the wheel filter is unchanged.

| Root | Last prime | j | u | e | s |
|--:|--:|--:|--:|--:|--:|
| 23631253 | 23631347 | 5 | 0 | -1 | 6 |
| 35979173 | 35979271 | 5 | 0 | 1 | 6 |
| 36738859 | 36738953 | 7 | 0 | -1 | 6 |
| 51374287 | 51374333 | 5 | 0 | -1 | 3 |
| 96822899 | 96822949 | 5 | 1 | 1 | 3 |
| 108536699 | 108536749 | 5 | 1 | 1 | 3 |

Reproduction of the finite census (standard JavaScript):
```js
const B=200_000_000, mark=new Uint8Array((B>>1)+1);
for(let p=3;p*p<=B;p+=2) if(!mark[p>>1])
  for(let q=p*p;q<=B;q+=2*p) mark[q>>1]=1;
const words=new Set();
for(let j=1;j<=7;j+=2) for(const u of [0,1]) for(const e of [-1,1]){
  const b=Array.from({length:9},(_,i)=>i<j?i%2:i>j?1-i%2:u);
  let w=0;
  for(let i=1;i<9;i++) w=3*w+1+e*(b[i]-b[i-1]);
  words.add(w);
}
const q=[]; let hits=0, foundPublishedWitness=false;
for(let p=3;p<=B;p+=2) if(!mark[p>>1]){
  q.push(p); if(q.length<9) continue;
  const s0=(q[1]-q[0])/2;
  for(let s=Math.max(2,s0-1);s<=s0+1;s++){
    let w=0;
    for(let i=1;i<9;i++){
      const v=(q[i]-q[i-1])/2-s;
      if(Math.abs(v)>1){w=-1;break;}
      w=3*w+1+v;
    }
    if(words.has(w)) {
      hits++;
      if(q[0]===23631253 && q[8]===23631347) foundPublishedWitness=true;
    }
  }
  q.shift();
}
if(!foundPublishedWitness) throw Error('known nine-prime witness missed');
if(hits!==6) throw Error('expected six verified intervals');
console.log(hits); // 6
```

I also checked 2,106,460 nonzero-slope residue cases (3<=k<=55, all seams, e=1, all odd primes up to N) by comparing the complement-difference test with direct residue occupancy. No empirical assumption is used for the wheel identity or the forced prime factors.

## Extension: six of eight literal rows witnessed below one billion

A second segmented scan produced actual witnesses for ten signed seam charts and six distinct literal outputs below one billion. This is an existence list, not a claim that either of the unlisted outputs is impossible. The `j,u,e,s` columns reconstruct each full list via `p_i = P+2(si+e*b_i)` as above. Each listed window was independently trial-divided at every integer position between its endpoints.

| j,u,e | P | last prime | s |
|---|--:|--:|--:|
| 5,0,-1 | 23631253 | 23631347 | 6 |
| 5,0,1 | 35979173 | 35979271 | 6 |
| 7,0,-1 | 36738859 | 36738953 | 6 |
| 5,1,1 | 96822899 | 96822949 | 3 |
| 3,1,1 | 239837333 | 239837431 | 6 |
| 5,1,-1 | 250677433 | 250677527 | 6 |
| 3,0,-1 | 562441993 | 562442087 | 6 |
| 3,1,-1 | 629493547 | 629493593 | 3 |
| 7,0,1 | 822109049 | 822109147 | 6 |
| 1,1,-1 | 834108277 | 834108371 | 6 |

The distinct six-bit rows and witness roots are `001010` at 23631253; `000010` at 36738859; `000101` at 96822899; `010100` at 239837333; `101000` at 562441993; `010000` at 834108277. The unlisted rows are `100000` and `000001`, the two outermost single-pulse end cases.
