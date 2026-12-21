# A Gilbreath tensor cut separates residue precision from real precision

The [mod-four carry tensor](https://github.com/eliottcassidy2000/math/blob/2089bd14c9ea50c06d64ccdf9ce8d743df15fed6/research/ramanujan_gilbreath_mod_four_pascal_carry_tensor.md) records which comparisons can change the next apex bit. Its [binary-face interpretation](https://github.com/eliottcassidy2000/math/blob/d51ed8bf08e911d91316cacc6ac11d7224351057/research/gilbreath_carry_tensor_permanent_anchored_face_floor_20261214.md) lets us ask the same two-error question that [Arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex) keeps separate: exact divisibility and small real error. This is a finite matrix flattening result, not an application of that preprint's asymptotic theorem.

## Exact residue cut and a permanent prime-prefix certificate

Let B be the 2^a × 2^b matrix of binary top-gap parity transitions, with row indexed by the low a binary address digits and column by the high b. The carry tensor T on ternary locations records the XOR over each binary face. Let L = [[1,0],[0,1],[1,1]], with the last row the free coordinate. Then the same cut through the ternary tensor is exactly
```
T = L^{⊗a} B (L^{⊗b})^t  over F₂.
```
Both L powers have left inverses (retain binary vertices), so rank_F₂(T)=rank_F₂(B). This sharpens support-only bounds and makes the residues independent of how the wildcard face sums are presented. For a fixed low cut, appending a high digit preserves the old B as the leading submatrix, so a full-row-rank witness stays full forever. It can be tested from prime residues modulo 4, not comparison signs or absolute gap sizes.

Using actual consecutive odd primes starting at 3, let transition i be ((p_{i+2}−p_{i+1})/2 − (p_{i+1}−p_i)/2) mod 2 with p_0=3. Exact binary elimination gave:
```
depth        cut (rows × cols)  rank   last used prime
256          16 × 16           15     1637
512          16 × 32           16     3691
1024         32 × 32           32     8179
4096         64 × 64           63     38917
8192         64 × 128          64     84059
16384        128 × 128         126    180539
32768        128 × 256         128    386129
65536        256 × 256         256    821663
```
Hence every larger dyadic mask at that *same eight-low-digit cut* needs at least 256 separated binary products. A moving balanced cut is not claimed. The lower bound also applies to an integral separated product representation with correct parity. It quantifies a bottleneck of this mask, not a bound on the left-wall value or on any particular nonlinear algorithm.

## A sharp real-versus-residue gap on the same admissible cut

Take a synthetic 2^m × 2^m binary vertex chart B(x,y)=x·y mod 2, x,y∈F₂^m. Such a chart integrates to an admissible gap-parity tape by taking prefix XORs (positive integer half-gaps can realize either parity). Put N=2^m. The least rank of an integer matrix agreeing with B modulo two is exactly m: the binary rank lower bound is attained by Σ_i x_i y_i over Z. But as a real 0–1 matrix B has rank N−1. Indeed its nonzero rows have squared norm N/2 and every pair intersects in N/4, so their Gram matrix is (N/4)(I+J). The singular values are N/2 once and √N/2 with multiplicity N−2. For 1≤r≤N−1 the best real rank-r squared Frobenius error is exactly (N−1−r)N/4. The same expression is a lower bound for approximating the full ternary tensor in real norm, simply by restricting to its binary-vertex submatrix. Conversely, a rank-m integral parity lift exists even on the full ternary chart: evaluate the m binary row/column factors on partial faces first, then sum their integer outer products. Thus tracking the arithmetic precision alone can miss an exponential real-rank obstruction already inside the genuine carry code.

The actual-prime bound is an exact residue result; the sharp Euclidean example is synthetic, not a prediction of prime correlations. To turn this kind of cut into a Gilbreath bound, one still has to bring integer comparisons or a range bound to the same marked cells; parity alone does not exclude a shallow {0,d} patch with odd d in the [deterministic inverse theorem](https://arxiv.org/abs/2607.08712).

### Replay

```js
const N=2_000_000,c=new Uint8Array(N+1),p=[];
for(let i=2;i*i<=N;i++)if(!c[i])for(let j=i*i;j<=N;j+=i)c[j]=1;
for(let i=3;i<=N;i+=2)if(!c[i])p.push(i);
const b=Uint8Array.from({length:p.length-2},(_,i)=>((p[i+2]-2*p[i+1]+p[i])/2)&1);
for(let k=4;k<=17;k++){
  const m=1<<(k>>1),n=(1<<k)/m,piv=Array(m).fill(0n);let rank=0;
  for(let y=0;y<n;y++){
    let v=0n;for(let x=0;x<m;x++)if(b[y*m+x])v|=1n<<BigInt(x);
    for(let x=m-1;x>=0;x--)if(v&(1n<<BigInt(x))){
      if(piv[x])v^=piv[x];else{piv[x]=v;rank++;break;}
    }
  }
  console.log(k,m,n,rank,p[(1<<k)+1]);
}
```
