# Arbitrary-width near-dyadic walls: exact shared-chart cells, not just eligible gates

Extend [Shannon's dyadic-width chart](https://github.com/eliottcassidy2000/math/blob/95b8ace6ab04757f5f365176c957b744f083fbc2/research/gilbreath_near_dyadic_window_shared_chart_exact_count_20261214.md) and [Hadamard's single-target thickening](https://github.com/eliottcassidy2000/math/blob/d47d5701bbe4904ac684638ca5ee17df21dc7f69/research/gilbreath_sparse_rule90_lift_chart_count_20261214.md). Fix N=2^S−1 and read every consecutive depth N−W+1 through N, for **any integer W** between 1 and 2^S. A generic lower-chart stencil must provide each transported gate's output residue and its two parents. The simple bound of three cells per gate wastes their large overlaps.

Both counts below are exact sizes of this **specified geometric stencil**, not lower bounds on an arbitrary encoding or on an active-gate-only chart for a particular realized tape. Input high-bit checks and selected sign XORs are separate.

## 1. Histogram of the gaps between Lucas submasks

If a≥1 is the gate output row and i its column, the eligible centers are those for which some 0≤δ<W has a+δ bitwise disjoint from i and a+δ<2^S. For fixed i, sort the submasks of its S-bit complement: 0=z_0<z_1<⋯. Each z_j thickens left to [z_j−W+1,z_j]. Once a=0 is excluded, the union has size Σ_(j≥1)min(W,z_j−z_(j−1)). The endpoint zero contributes no positive row.

A consecutive jump that turns on free bit j and resets the lower free submask U has length 2^j−U. As the lower free set varies, U takes every integer from 0 to 2^j−1. For each such choice, the high positions independently give three states: not free, free but off, free and on. Hence at bit j every gap length g=1,…,2^j occurs with multiplicity 3^(S−1−j) when summed over all i. The eligible **gate** count is exactly
```
G(S,W) = Σ_(j=0)^(S−1) 3^(S−1−j) Σ_(g=1)^(2^j) min(W,g).
```
The inner sum is u(u+1)/2+(2^j−u)W with u=min(W,2^j), so this formula takes O(S) arithmetic operations. Its discrete marginal cost is Σ_j 3^(S−1−j)(2^j−W)_+, decreasing in W. Shannon's dyadic-width expression is recovered by splitting at j=log₂W; this works unchanged at widths 27 and 127.

## 2. Count the full union of parent cells and output cells

Let B_a be the union of eligible gate columns at row a. For a fixed target with n>a the Pascal recurrence places every member of its B_a in the union of the two parent sets of its B_(a+1): parity gives their symmetric difference, a subset of their union. If a queried target equals a<N, its singleton column zero is also seen by the largest target N, whose coefficient at zero is one. Therefore for each row a−1<N the **whole** required cell set is precisely B_a∪(B_a+1); any output at that row is already covered by the parents. Row N contributes column zero only.

For a fixed cell-column i≥1, this parent union thickens the OR of the two submask sets for i and i−1. Write i=2^k(2I+1), k=v₂(i). Above bit k the two complements agree, and below or at bit k their allowed low labels are exactly the integer interval [0,2^k]: one set gives [0,2^k−1], the other adds 2^k. Thus there are blocks of length 2^k+1 indexed by high submasks, at stride 2^(k+1). Internal gaps all equal 1. If consecutive allowed high addresses differ by g, the interblock gap is 2^(k+1)g−2^k. For i=0 the parent set already contains all 2^S−1 positive rows. Adding the terminal root and summing internal gaps over k gives 3^S. The same high-submask gap histogram now gives the full situated **cell** count:
```
C(S,W)=3^S+
  Σ_(k=0)^(S−1) Σ_(j=0)^(S−k−2)
       3^(S−k−2−j) Σ_(g=1)^(2^j) min(W,2^(k+1)g−2^k).
```
Empty sums vanish. The inner sum is again a truncated arithmetic progression, so at most O(S²) arithmetic operations suffice. Width one recovers (3^(S+1)+1)/2−2^S; width 2^S recovers the complete gap triangle 2^S(2^S+1)/2.

At ceiling 4095 the exact same-chart counts are:
```
width      gate centers     lower cells
1               527345          793066
3               962022         1109646
16             2007800         2060296
27             2480085         2520558
127            4436999         4452736
4096           8386560         8390656
```
The width-16 supplied geometry uses about 2.06 million lower cells, rather than the loose three-parent bound of about 6.02 million. These are **not** ranks of signs or counts of active half-modulus sites: the earlier observed ranks 16,2,0 on successive heights of precision are fully compatible. This measures what it costs to retain the situated residue information behind the XORs, without saying what actual prime signs choose or what the wall height is.

## Replay

Checks all 254 widths through S=7 against literal enumerations and all covered dyadic widths against the earlier formula.

```js
function T(j,W){
 const L=2**j,u=Math.min(L,W);return u*(u+1)/2+(L-u)*W;
}
function centers(S,W){let s=0;for(let j=0;j<S;j++)s+=3**(S-1-j)*T(j,W);return s;}
function cells(S,W){let s=3**S;for(let k=0;k<S;k++)for(let j=0;j<S-k-1;j++)for(let g=1;g<=2**j;g++)s+=3**(S-k-2-j)*Math.min(W,2**(k+1)*g-2**k);return s;}
function brute(S,W){const N=(1<<S)-1,B=new Set(),C=new Set([N+",0"]);for(let n=N-W+1;n<=N;n++)for(let a=1;a<=n;a++)for(let i=0;i<=n-a;i++)if(((n-a)&i)===i){
 B.add(a+","+i);C.add((a-1)+","+i);C.add((a-1)+","+(i+1));C.add(a+","+i);
 }return [B.size,C.size];}
let checks=0;
for(let S=1;S<=7;S++)for(let W=1;W<=2**S;W++){
 const [B,C]=brute(S,W);let D=3**S;for(let j=0;j<S;j++)D-=3**(S-1-j)*Math.min(W,2**j);if(C-B!==D)throw Error('overhead');if(B!==centers(S,W)||C!==cells(S,W))throw Error([S,W,B,C]);
 if(!(W&(W-1))){const b=Math.log2(W),m=S-b;const old=(3**m*W*(5*W-1)+W*(W-1))/4-2**m*W*W;if(B!==old)throw Error("old dyadic");}
 checks++;
}
console.log({checks,values:[1,3,16,27,127,4096].map(W=>[W,centers(12,W),cells(12,W)])});
```

## The two gap histograms agree away from powers of two

There is a simpler exact expression for the extra lower-chart cells:
```
C(S,W)−G(S,W) = 3^S − Σ_(j=0)^(S−1) 3^(S−1−j) min(W,2^j).
```
In particular if W=2^b, the extra cells count is exactly **W(3^(S−b)+1)/2**. This replaces the double sum by O(S) work for arbitrary widths as well. For a general W between 2^b and 2^(b+1), the excess is linear between those endpoints.

Proof: the center histogram has multiplicity (3^(S−ceil(log₂ d))−1)/2 at a gap length d in range. For an interblock parent gap d=2^k(2g−1), the exponent k=v₂(d) is forced, and g=(d/2^k+1)/2. Summing the relevant high-digit multiplicities gives (3^(S−k−1−ceil(log₂ g))−1)/2. The equality k+ceil(log₂ g)=floor(log₂ d) holds including when g=1. So the parent interblock and center histograms agree whenever d is not a power of two. At d=2^j, the center histogram exceeds the parent interblock one by exactly 3^(S−1−j) (zero counts outside the indicated ranges). The base term 3^S accounts for all internal parent gaps and the boundary row/column, so subtracting the two weighted histograms proves the formula. The replay also verifies this difference at all 254 tested widths.

## Two arbitrary target times: a four-state carry count and exact nesting

Let B(n) be the eligible **gate center** set of one target n. For n≤m put d=m−n. On row a≤n, the common columns are the submasks of both n−a and m−a. Writing x=n−a gives the exact overlap
```
|B(n) ∩ B(m)| = Σ_(0≤x<n) 2^popcount(x AND (x+d)).
```
This is a digit dynamic program with just four states: process the bits of x from low to high, keeping the carry in x+d and the borrow in (n−1)−x. At each selected x bit double the branch weight precisely when both that bit and the corresponding x+d bit are 1; discard final nonzero borrows. This uses O(log(2+m)) arithmetic steps even if n and m are not close or dyadic. In particular it prices the chart *union* separately from [Gauss's dictionary of compressed sign profiles](https://github.com/eliottcassidy2000/math/blob/0767c4bbfaff43db07215514395607a6fcae5d2b/research/gilbreath_arbitrary_window_lucas_profile_dictionary_20261214.md), which assumes the lower residues are already supplied.

For n<m, exact nesting is especially rigid:
```
B(n) ⊆ B(m)  iff  2^v₂(m−n) ≥ n .
```
Indeed if 2^v≥n, all x<n use only bits below the first nonzero bit of d, and addition preserves them. If 2^v<n, choose x=2^v; that occupied bit is erased by adding d and certifies a missing center. In particular, below a ceiling 2^S−1 the *only* positive earlier targets whose gate charts are entirely free are earlier all-ones depths. The width-16 last window at ceiling 4095 is therefore not a consequence of nesting 16 independent charts. The criterion concerns gate centers, not arbitrary encodings or accidental absences among the active half-modulus sites.

For 27 and 127, the two gate counts are 155 and 2,059, the overlap is 101, so retaining depth 27 adds 54 centers. For 26 and 127, depth 26 by itself is smaller (147) but the overlap drops to 56, so it adds 91 centers instead. The 15 chart is wholly contained at 127. For 4080 and 4095, the shared centers are 137,505 and the union is 900,545, compared with 2,007,800 centers to cover *every* intervening time. These absolute-time cone intersections are a different use of 27 and 127 from the [translation overlap of Collatz parity reads](https://github.com/eliottcassidy2000/math/blob/b19a54483f0b16b7f9baee798c8d63b97cd09a89/research/hardy_collatz_27_127_signed_cubes_rule90_overlap_and_endpoint_order_20261214.md).

```js
function overlap(n,m){
 const d=m-n,U=n-1;
 if(n===0)return 0;
 let W=Array.from({length:2},()=>Array(2).fill(0));W[0][0]=1;
 for(let k=0;k<=Math.floor(Math.log2(Math.max(U,d,1)));k++){
  const b=Math.floor(d/2**k)%2,e=Math.floor(U/2**k)%2,Z=Array.from({length:2},()=>Array(2).fill(0));
  for(let c=0;c<2;c++)for(let u=0;u<2;u++)for(let x=0;x<2;x++){
   const sum=x+b+c, y=sum%2, nC=sum>>1, nU=+(e-u-x<0);
   Z[nC][nU]+=W[c][u]*(x&&y?2:1);
  }W=Z;
 }return W[0][0]+W[1][0];
} 
const pc=x=>{let v=0;for(;x;x&=x-1)v++;return v;};
let checks=0;
for(let m=1;m<=150;m++)for(let n=1;n<=m;n++){
 let a=0,b=0,d=m-n;for(let x=0;x<n;x++){a+=2**pc(x&(x+d));b+=2**pc(x);}
 if(overlap(n,m)!==a)throw Error('carry');
 if((a===b)!==(d===0||(d&-d)>=n))throw Error('nest');
 checks++;
}
console.log(checks); // 11325
```
