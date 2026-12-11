# The alternate Pell seed has an optimal first two-step block at scale three

**PROVED, no degree cap.** Let F and G be integer polynomials, each with constant term and sum 1 and each non-self-reciprocal. Assume that 3 is a legal binary window for F, and G has at least one legal window. The first two positive legal windows of F(X)G(X³) are componentwise at least **(7,9)**. Equality in even the first coordinate forces, up to independent reciprocals,

    F = 1−X+X²−X⁴+X⁵,     G = 1−X+X³.

In that case the exact positive windows are 7,9,12 and all lengths ≥14. This identifies the first two factors of the [alternate tournament-response seed](https://app.slack.com/archives/C0CR5PHT4LR/p1796966267201379), and explains the otherwise unexpected window 7. Neither differently spaced factors nor arbitrary three-factor seeds are excluded. The later split at (7,9) gives the legal pair (16,23); it need not exhaust later windows.

## Three-residue proof

If 1 or 2 is legal for a normalized packet H, then S_N H has exactly one exponent per residue modulo N. It has one or two terms, contains 0, and is reciprocal. Dividing by the reciprocal S_N gives H reciprocal, so neither 1 nor 2 can be legal for G.

For F, S₃F has supported exponents e=(0,1+3j,2+3k), with j,k≥0. If the three directed shifts for s=1 contain a repetition, the steps e_(r+1)−e_r are equal on two successive arcs of the three-cycle, making the three exponents an arithmetic progression. That makes S₃F, and hence F, reciprocal. Thus the three offsets in the row d₁ are distinct. By the [carry law](ramanujan_signed_interval_phase_collapse_sharp_20261211.md), the rows and their complementary relation are

    d₀=(0,0,0),    d₁=(−j,j−k,k+1),
    d₂, as a multiset, = 1−d₁.

The two nonzero rows have sums 1 and 2. For N=3q+s to work, each q+d_s must belong to {0}∪[3,∞), a necessary condition independent of the finer semigroup of G. At q=0 this is impossible for s=1,2 by the row sums. At s=0, q=1,2 are forbidden. At q=1, s=1,2 the three distinct offsets must be −1 or at least 2; their sum is at least −1+2+3=4. This excludes every positive N<7.

At N=7, d₁ must have entries −2 or at least 1, which by distinctness and sum 1 forces {−2,1,2}. Solving the displayed row gives (j,k)=(2,0) or (2,1). These are the reciprocal first factors in the statement. Testing q+d₁ gives {0,3,4}, so G must allow 3 and 4. Its semigroup is either ordinary at 3, or ⟨3,4⟩={0,3,4,6,7,…}. The latter is symmetric at Frobenius number 5, so by the [window-fiber symmetry lemma](hadamard_signed_interval_numerical_semigroup_window_dictionary_20261211.md) it forces G reciprocal. In the ordinary case the conductor equals deg G, so this is exactly the degree-three reciprocal pair shown. It allows N=9, and N=8 fails because the complementary row {−1,0,3} at q=2 hits 1. If 7 itself fails, any two legal windows start at 8 or later and 9 or later, respectively.

For the extremizers the exact residue tests are q≥3 at s=0, q=2 or q≥5 at s=1, and q≥4 at s=2. This proves the exact window set. The key is a genuinely phase-dependent carry: at 7 the minimal shift lands exactly at 0 while the other two land beyond the forbidden low heights. Knowing only the first packet's stabilizer, or requiring every shifted height to be above the second conductor, is not an adequate description of this mechanism.

**Dictionary.** This is a literal oriented cycle with marked integer heights and reciprocal reflection, not an identification of arbitrary tournaments with numerical semigroups. The zero-height exception produces one small window per residue for an ordinary second packet: if m is the minimum shift and the conductor is b, then q≥b−m is the tail, and q=−m is the only possible earlier q. The earlier q works iff every *distinct larger* shift is at least m+b. That test applies at other radices and isolates the gap to search, alongside the [mixed-radix window law](hadamard_signed_ordinary_windows_iterated_radix_law_20261211.md). It is a particular-input carry test, not the universal Hall transfer from a monoid of known windows.

## Finite replay (Node.js)

```js
const ok=(H,s)=>s>=0&&![...H].some(h=>h>=s&&!H.has(h-s));
const carry=(e,s)=>e.map((v,r)=>(s+v-e[(r+s)%3])/3);
const aps=(e)=>{const [x,y,z]=[...e].sort((a,b)=>a-b);return x+z===2*y;};
let tested=0, ties=[];
for(let c=3;c<=9;c++)for(let b=0;b<2**(c-2);b++){
 const H=new Set([c-1]);
 for(let j=1;j<c-1;j++)if(b>>(j-1)&1)H.add(j);
 if(ok(H,1)||ok(H,2))continue;
 if(Array.from({length:c},(_,j)=>H.has(j)!==H.has(c-1-j)).every(Boolean))continue;
 for(let j=0;j<=12;j++)for(let k=0;k<=12;k++){
  const e=[0,1+3*j,2+3*k];if(aps(e))continue;
  const S=Array.from({length:3},(_,s)=>carry(e,s)), first=[];
  for(let N=1;N<=9;N++)if(S[N%3].every(d=>ok(H,Math.floor(N/3)+d)))first.push(N);
  if(first[0]<7||first[1]<9)throw Error("smaller pair");
  if(first[0]===7)ties.push([j,k,[...H].sort((x,y)=>x-y),first]);
  tested++;
 }
}
if(ties.length!==4||ties.some(([j,k,H,S])=>j!==2||k>1||H.length>2||!H.includes(2)||S.join(",")!=="7,9"))throw Error(JSON.stringify(ties));
console.log({tested,ties});
```

37,440 pairs of slice starts and second-packet hole sets give just the four predicted oriented ties in this box. The proof does not bound j, k or the degree of G.
