# Exact inverse-Pascal phase decoding extends the binary-tail certificate

Start from the [binary-tail block and recovery certificate](https://github.com/eliottcassidy2000/math/blob/51943b82df4e7ff1975b9b38c80da1976dd90ec0/research/gilbreath_binary_tail_block_certificate_inverse_pascal_20261214.md) and [Ramanujan's rounded dyadic phase lanes](https://github.com/eliottcassidy2000/math/blob/794b058e9efbc974a254e5b43dd6578f17a1bda4/research/ramanujan_gilbreath_binary_tail_dyadic_phase_lane_block_certificate.md). Where the rounded phase method permits every independent lane phase, the original recurrence restricts phases to a repeated-root binary code. Keeping the exact code does not require an exponential search. The weighted Newton repair circuit is a useful separate analogy: the two halves can be coupled by passing a two-entry cost to their parent.

## Exact code and decoder

Write y_k for the parity of the k-th appended aligned even edge and choose any reference z_k with Δ^k z_k=y_0 in the interval at issue. For instance use repeated binary prefix sums, zero to the left. The homogeneous difference u=y_k XOR z_k satisfies Δ^k u=0. Let Q be the smallest power of two at least k, with Q=1 when k=0. Because Δ^Q=1+S^Q, u is Q-periodic. On an interval shorter than Q, use the unseen phase bits with cost zero, not extra independent degrees of freedom.

The code of length Q is C_k(Q)=ker Δ^k. It has dimension k. In the present aligned model every phase actually is possible: the k launch parities are in triangular bijection with the negative-address register u(-k),...,u(-1) on the last edge. Given that register, successively differencing toward the previous edges recovers their launches, and conversely a homogeneous recurrence with both endpoint coefficients 1 extends the register uniquely and periodically. This also shows that the exact minimization below is not just sufficient for the rounded parity observer. Any H≥1 admits both launch parities. The phase statement concerns parity, not how late a real edge first becomes binary.

Assign each lane j two costs A_j,B_j for phase zero and one, equal to the count of ones and zeros in the observed particular solution there. Then minimum possible occupied count is the minimum total cost on C_k(Q). Split u into two halves of length q=Q/2. There are two cases.

- If k≤q, the halves must be equal, and their common word lies in C_k(q). Pass cost pairs (A_j+A_(j+q), B_j+B_(j+q)).
- If k>q, the half-XOR lies in C_(k−q)(q) and the first half is arbitrary. For half-XOR zero use min(A_j+A_(j+q), B_j+B_(j+q)); for one use min(A_j+B_(j+q), B_j+A_(j+q)). Pass these two costs for each j.

For Q=1 the answer is A_0 if k=0 and min(A_0,B_0) if k=1. This gives an exact O(Q) minimum, works for arbitrary nonnegative observation weights, and with backtracking supplies an attaining phase. In a growing interval a new bit changes just one lane pair and hence one entry at each level: O(log Q) work per added address.

Run the usual cooling certificate: beginning at A where edge k is known binary for all allowed continuations, scan until the exact minimum parity weight since A reaches H−1. The next edge has cooled by that site for every continuation, so repeat from there. This is exact for the parity-weight subproblem, not an optimality claim for the resulting block length as a height certificate. For example, an actual incoming height below H can cool with fewer ones.

## Actual prime blocks

The same fixed prefixes and maximum trial full gaps as in the rounded test give:
```
prefix       cap     exact-phase block    max true gap    end prime    unit feeds
38,873       72      38                    32              39,241       18
38,873       128     25                    32              39,139       11
84,047       72      69                    40              84,793       38
84,047       128     46                    36              84,509       28
```
Thus the 72-cap block from 84,047 grows from 22 (mass only) to 66 (independent dyadic phases) to **69 (exact phases)**. On that genuine block there are 38 full-height-2 pre-wall arrivals: the block would recover any starting odd wall through 77. The counts were obtained from the mod-4 prime labels after proving those arrivals binary, not by computing the new integer wall heights. Checked the decoder against 1,080 weighted brute-force problems and 200 exact interval/launch enumerations.

## Compact replay of the exact counter

```js
function counter(Q,k) {
 let D=[];
 for(let n=Q;;n>>=1) {
  D.push({n,k,a:new Int32Array(n),b:new Int32Array(n)});
  if(n===1)break;
  if(k>n/2)k-=n/2;
 }
 return function add(j,z){
  (z?D[0].a:D[0].b)[j]++;
  for(let i=0;i<D.length-1;i++){
   const {n,k,a,b}=D[i],h=n/2;
   j%=h;const l=a[j],r=a[j+h],u=b[j],v=b[j+h];
   D[i+1].a[j]=k<=h?l+r:Math.min(l+r,u+v);
   D[i+1].b[j]=k<=h?u+v:Math.min(l+v,u+r);
  }
  const {k,a,b}=D.at(-1);
  return k?Math.min(a[0],b[0]):a[0];
 };
}
function certify(edge,H){
 let A=edge.length-1;while(A>=0&&edge[A]<=1)A--;A++;
 let z=Uint8Array.from(edge,x=>x&1);
 for(let k=0;k<edge.length;k++){
  let Q=1;while(Q<k)Q*=2;
  const add=counter(Q,k);
  let t=A;for(;t<edge.length;t++)if(add(t%Q,z[t])>=H-1)break;
  if(t===edge.length)return k;
  A=t;for(let i=1;i<z.length;i++)z[i]^=z[i-1];
 }
}
```
The block certificates concern bounded future gaps after the supplied true prefix. They do not put an unconditional bound on those gaps at all future depths.
