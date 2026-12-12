# Every non-power-of-two erase time at half-gap cap three

**Exact integer spectrum.** On a two-sided positive half-gap word of cap 3, move one point while preserving every gap parity. Ignore the trivial unmoved case. The possible finite first-equality rows of the two absolute-difference arrays are **1 and all integers ≥3 that are not powers of two**. In particular row seven can be reached using only half-gaps 1,2,3, but row eight cannot. This construction is a low-alphabet integer complement to the large-height signed chambers in the [Mersenne ladder](https://github.com/eliottcassidy2000/math/commit/74410268bac9bb6ba4f27b7fb234eb68bd5fda7a) and [common-sign popcount analysis](https://github.com/eliottcassidy2000/math/commit/4872cfc77333f8b8aa21b309edf86cad7105245a).

**Exact arithmetic contrast.** If both bracketed words must be residue admissible at the same time individually, any non-immediate erasure is at row 3, and the union of their sites is forbidden modulo 5. No non-immediate cap-three switch has a jointly admissible union. This is not a statement about consecutive-prime realizations of individually admissible words, nor is it a proof of Gilbreath.

## 1. The whole difference is one or two marks in a single zero run

Fix the convention D(a)_i=|a_(i+1)−a_i|. Preserving parity means the point move changes its adjacent gaps by ±t for nonzero even t. Under the cap 3, the only possibility is a swap of neighboring 1 and 3. The two arrays agree in parity on every row. Their first rows lie in {0,1,2}; the common middle comparison is 2 and unchanged. A flanking comparison changes only if its raw neighbor is odd: a 2 reads both raw inputs as 1, while a 1 or 3 reads them as 0 and 2 in some order. Thus the first-row difference of the two high-bit masks is empty, a single mark, or two marks two sites apart.

Use the [maximum cone rule](https://github.com/eliottcassidy2000/math/blob/e9b685aeef9a10e75d3c5a7b9e8c25c6547cc55f/05-knowledge/results/cauchy_gilbreath_exact_maximum_cone_pascal_kernel_20261212.md). In any later backward cone whose first-row base contains a 1, both apices lie in {0,1}: a 2 would require an entirely extremal {0,2} base. Since the parity agrees, there is no difference in that cone. On a first-row parity-zero run, divide by two and the read is literally the XOR Pascal matrix. So the only windows to test lie wholly inside the marked zero run. These facts use the cap on the whole relevant backwards cone. The result is stated for a two-sided capped word, or finite words with the parity barriers inside the word. To insert one of the explicit switches in arbitrary exterior material, add a sufficiently wide cap-three margin: all potentially affected cones through the erasure row then lie in the capped region, and equality propagates forever afterwards regardless of the exterior.

If there is exactly one mark, the opposite flank is a low-bit 1, so the mark is the **second** site from that barrier. If both marks occur, they and the unchanged middle site belong to the same zero run. If the run is unbounded on either side, ever longer finite subruns below give survivors at arbitrarily late depths and there is no finite erasure. The rest treats a finite run of length W.

## 2. A carry-free rectangle computes the last survivor

For the single mark, reflect if necessary so its index in the zero run is 1. After t additional rows it can contribute at window starts 0 and 1, with coefficients t mod 2 and 1, respectively, when the windows fit. It survives through t=W−2, and survives at t=W−1 precisely when W is even. Thus the raw first equal row is W+1 when W is even, and W when W is odd. Both are odd.

For two marks at indices a,a+2 (0≤a≤W−3), the XOR at start j after t additional rows is

    binom(t,a−j) + binom(t,a+2−j)
       = binom(t+2,a+2−j)  (mod 2).

The identity uses (1+X)^2=1+X² over F₂. Write e=a+2−j and f=t+2−e. The window fits iff 0≤j≤W−t−1, which together with the nonzero-coefficient requirement is precisely

    0 ≤ e ≤ L=a+2,     0 ≤ f ≤ R=W−a−1,     e & f = 0.

Here the disjoint binary supports come from Lucas; e+f=t+2. Therefore the **raw erasure row** is the exact scalar

    F(L,R) = max{e+f : 0≤e≤L, 0≤f≤R, e & f=0}.

Both L,R≥2. Its explicit evaluation is: if L & R=0, then F=L+R. Otherwise take b to be the highest bit present in both L and R. Above b the maximum uses their union bits. At b it can set only one copy of that bit; the other bound becomes slack and can fill all the remaining lower bits. Thus retain the union bits strictly above b and set bits b,b−1,…,0 to 1. To justify that no other choice is larger, process bits from high to low: before encountering the first shared 1, using an available 1 keeps both bounds tight and is lexicographically forced at that position; at the first conflict the stated choice attains the absolute all-ones upper bound for the remaining bits. This is a direct two-lane version of the [single-mark carry-free lifetime](https://github.com/eliottcassidy2000/math/blob/94e05094ca195b329ffd76f6068e3bc49b7c7fb2/05-knowledge/results/hardy_gilbreath_height_two_pulse_exact_lifetime_20261212.md).

No maximum with L,R≥2 can be a power of two: a disjoint sum equal to such a power uses one summand equal to the power and the other zero, and the other lane can add 1. Conversely all even non-powers r≥6 can be represented as a disjoint split r=L+R with L,R≥2 (take one highest bit and the remaining bits). Choose W=r−1 and a=L−2. All odd r≥3 are obtained by the single-mark construction with even W=r−1.

Explicitly, bracket W+1 raw odd gaps by two 2s and make every interior gap 3 except one 1. In the odd-r construction move that 1 between the first two odd slots; one flank is invisible. In the even case move it between the adjacent slots producing indices a,a+2 above (with the left guard indexed zero, the two raw slots are a+2 and a+3). The two words have exactly the required row-one mask. Immediate equality is witnessed by 2,1,3,2 ↔ 2,3,1,2. A cap of two permits no nontrivial parity-preserving move.

## 3. What the prime wheels forbid at this same cap

In a cap-three admissible bracket the odd run containing the swap consists of 3s except for its single 1. Indeed only 1 moves the coordinate mod 3 on such a run, and two such moves visit all three classes, ruling out either assignment. At both ends of that odd run there is a raw 2, so up to reflection each bracket is

    2, 3^l, 1, 3, 3^s, 2    ↔    2, 3^l, 3, 1, 3^s, 2.

An unbounded odd run is impossible even for one admissible branch: four successive 3s would visit all residues mod 5. Both branches being admissible forces l,s≤2, since each side may acquire one extra 3. There are only nine pairs. Test their partial sums modulo 3,5,7 (ordinary offsets are twice those sums, and primes above 7 cannot obstruct these short sets). The only separately admissible pairs are:

| (l,s) | First equality | Joint union |
|---|---:|---|
| (0,0) | 1 | admissible |
| (1,1), (1,2), (2,1), (2,2) | 3 | forbidden mod 5 |

All obstructions are inherited by any larger word containing the bracket. The immediate entry can have compatible exterior but this table alone does not guarantee that an arbitrary exterior stays admissible. The four delayed rows of the table do not say their two alternatives are realized as actual primes.

Dilating the explicit integer brackets by a primorial does make their unions admissible: all odd primes up to the number of union sites see just one class, and larger primes cannot be filled. However that cost is genuinely large for these particular compact templates. For odd latency r the displayed single-mark variant contains r−1 successive half-gaps 3. Any odd prime p≤r other than 3 must divide a jointly admissible dilation factor, since the r progression points otherwise exhaust the p-wheel. Conversely dilation by the product through r+O(1) is enough, so the log of its minimum dilation is asymptotic to r along these odd latencies by the prime number theorem. The even examples similarly have log dilation between (1/2+o(1))r and (1+o(1))r. This is a height cost for this explicit family, not a bound on other signed chambers or the unrestricted near-linear packing constructions.

### All seven distinct delayed words occur among actual consecutive primes

The local arithmetic classification can be realized on both sides, though not in a single common translated placement. Here are actual consecutive prime blocks for every distinct delayed half-gap word in the four unordered pairs; each row lists inclusive endpoints.

| Half-gap word | Prime interval |
|---|---|
| 231332 | 135,589 to 135,617 |
| 233132 | 43 to 71 |
| 2313332 | 71,329 to 71,363 |
| 2331332 | 302,563 to 302,597 |
| 2333132 | 7,447,057 to 7,447,091 |
| 23313332 | 116,025,043 to 116,025,083 |
| 23331332 | 14,778,667 to 14,778,707 |

For example, 233132 occurs on 43,47,53,59,61,67,71; its variant 231332 occurs on 135589,135593,135599,135601,135607,135613,135617. Relative translation gives identical third and later difference rows, but the union of the *normalized relative sites* is still inadmissible modulo 5. These are checked prime occurrences, not a Hardy–Littlewood inference. The final replay verifies exact consecutiveness by testing every integer in each short interval by trial division, independently of how the locations were found.

## Exact replay

```js

const D=a=>a.slice(1).map((x,j)=>Math.abs(x-a[j]));
function exact(a,b){
 let r=0;
 while(a.join()!==b.join()){a=D(a);b=D(b);r++;}
 return r;
}
function F(L,R){
 const k=L&R;if(!k)return L+R;
 const b=2**Math.floor(Math.log2(k));
 return (L|R)&~(2*b-1) | (2*b-1);
}
function checked(W,a){
 let zlast=-1;
 for(let t=0;t<W;t++)for(let j=0;j<W-t;j++){
  const tap=k=>k>=0&&k<=t&&(k&t)===k;
  if(tap(a-j)!==tap(a+2-j))zlast=t;
 }
 return zlast+2;
}
let rectangles=0,construct=0;
for(let W=3;W<=64;W++)for(let a=0;a+2<W;a++){
 const L=a+2,R=W-a-1,ans=F(L,R);
 let max=0;
 for(let i=0;i<=L;i++)for(let j=0;j<=R;j++)if(!(i&j))max=Math.max(max,i+j);
 if(ans!==max||ans!==checked(W,a))throw Error("carry rectangle");
 rectangles++;
}
for(let r=3;r<=128;r++){
 if(!(r&(r-1)))continue;
 const W=r-1, a=Array(W+3).fill(3);
 a[0]=a.at(-1); a[0]=a[W+2]=2;
 let i=1;
 if(r%2===0)i=2**Math.floor(Math.log2(r));
 const b=a.slice();a[i]=1;b[i+1]=1;
 if(exact(a,b)!==r)throw Error("construct");
 construct++;
}
function offsets(a){const s=[0];for(const x of a)s.push(s.at(-1)+x);return s;}
const bad=(s,p)=>new Set(s.map(x=>x%p)).size===p;
const ad=s=>[3,5,7].every(p=>!bad(s,p));
let brackets=[];
for(let l=0;l<=2;l++)for(let s=0;s<=2;s++){
 const a=[2,...Array(l).fill(3),1,3,...Array(s).fill(3),2],b=a.slice();
 [b[l+1],b[l+2]]=[b[l+2],b[l+1]];
 let A=offsets(a),B=offsets(b);
 if(!ad(A)||!ad(B))continue;
 let r=exact(a,b),ok=ad(A.concat(B));
 if(l+s===0 ? !(r===1&&ok) : !(r===3&&!ok&&bad(A.concat(B),5)))throw Error("bracket");
 brackets.push([l,s,r,ok]);
}
if(brackets.length!==5)throw Error("arithmetic tally");
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const occ=[["231332",135589,135617],["233132",43,71],["2313332",71329,71363],["2331332",302563,302597],["2333132",7447057,7447091],["23313332",116025043,116025083],["23331332",14778667,14778707]];
for(const [w,L,R] of occ){let p=[];for(let i=L;i<=R;i++)if(prime(i))p.push(i);if(p[0]!==L||p.at(-1)!==R||p.slice(1).map((x,i)=>(x-p[i])/2).join("")!==w)throw Error("actual primes");}
console.log({rectangles,construct,brackets,actualPrimeBlocks:occ.length});

```
