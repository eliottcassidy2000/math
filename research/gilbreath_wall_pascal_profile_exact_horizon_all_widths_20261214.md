# The first complete Pascal-profile window at every width

The [Pascal factor-language identification](https://github.com/eliottcassidy2000/math/blob/c213eb56925a2367d80d071adaf2fa3066357210/research/gilbreath_wall_profiles_pascal_language_exact_dictionary_and_dyadic_horizon_20261214.md) shows that the width-L dictionary has L²−L+2 profiles (including zero) and gives the first common physical ceiling at dyadic widths. Here is that ceiling T(L) at **every** width.

* T(1)=1.
* If L=K+1 for a power of two K, then **T(L)=3K**.
* Otherwise take M to be the smallest power of two ≥L, and Q the smallest power of two ≥M+2−L. Then **T(L)=L+2M−Q−1**.

Thus width 27 first completes at 82, width 127 at 378, and the widths 32,33,34 complete at 93,96,129. The formula is for available transport columns, not their activation in a supplied prime chart.

## Representations

Use ascending words from w_i(u)=1 if u≥0 and u&i=i, else zero. A factor with first coordinate u and length L appears by physical ceiling u+L: its last coordinate is the remaining time T−a of a gate with a≥1. All nonzero profiles have a witness with that last coordinate at least i. The zero profile is included as in the earlier dictionary.

At a block size M≥L a window crosses at most two blocks. The bits of i below M specify an identical low template on each allowed block. The high bits say which blocks are allowed. The cyclic case and the off→on clip can be represented with last coordinate ≤2M−1: use high mask 0 or the 0→1 crossing for high mask 1. Any on→off clip can be represented across the boundary 2M, with mask i=M+j, 0≤j<M. These are precisely the three nonzero families in the [arbitrary-window dictionary](https://github.com/eliottcassidy2000/math/blob/0767c4bbfaff43db07215514395607a6fcae5d2b/research/gilbreath_arbitrary_window_lucas_profile_dictionary_20261214.md#the-carry-at-the-window-boundary-is-one-bit).

## Generic case: M/2+2≤L≤M

Here Q≤M/2 and M−L≥Q/2−1. An on→off clip has a suffix of length b from its on block followed by L−b zeroes. The representation at 2M already fits the proposed ceiling if b≥Q+1.

Otherwise let q be the smallest power of two ≥b, so q≤Q. Its last b symbols use only the low bits of j modulo q: all address bits between q and M are set on the final q positions. Move the clip to the end of a q-block at coordinate M−1. To get the same low template take low mask j mod q and high mask M/q−1 (all ones). The first on block now ends at M−1 and is followed by M−q zeroes before the next on block. There are enough because q−b≤Q/2−1≤M−L. Thus this moved profile occurs by L+M−b≤2M−1. The cases with no wrap or opposite clip were already visible by ceiling 2M; all are covered since the proposed ceiling is at least 2M+1.

For necessity consider Q+1 ones followed by L−Q−1 zeros, using i=M at the 2M boundary. Suppose it starts earlier. A positive i with q=2^v₂(i) has runs of ones of length exactly q, on odd q-block indices marked by the high mask i/q. The mask zero cannot give a trailing zero after ones. The hard word needs q≥2Q and a block end before 2M. If q≥M there is no such end, since the first odd block ends at 2q. Otherwise put K=M/q. For a high mask below K its block-observer is K-periodic, so the next allowed block is no more than K blocks away. For a high mask at least K, the current on block is at least K, and the all-ones block index 2K−1 is allowed and occurs strictly later than the current block (which ends before 2M). Again the next on block is at most K blocks away. Hence the trailing zero run is at most M−q≤M−2Q. But the requested zeros number L−Q−1≥M−2Q+1. Contradiction. The hard word therefore has first ceiling L+2M−Q−1.

## One beyond a power of two

At L=K+1, the width crosses exactly one boundary when the block size is K. Use block crossings 0→1 for cyclic and off→on, and 1→2 for on→off, so all last coordinates are at most 3K−1. The word consisting of one 1 followed by K zeros requires first coordinate at least 2K−1. For i<K the ones repeat K apart. For K≤i<2K, any earlier first 1 would see another 1 at 2K−1, within K steps. For i≥2K there is no first 1 before 2K. The witness i=K at coordinate 2K−1 attains the bound. This covers L=2,3 as well as large widths.

## Independent finite replay

```js
const pow=n=>{let q=1;while(q<n)q*=2;return q;};
function closed(L){
 if(L===1)return 1;
 if(pow(L-1)===L-1)return 3*(L-1);
 const M=pow(L),Q=pow(M+2-L);
 return L+2*M-Q-1;
}
const rows=[];for(let n=0;n<closed(127);n++){
 const a=rows[n-1]?.slice()??[];
 for(let i=0;i<=n;i++)a[i]=((a[i]??0n)<<1n)|BigInt((n&i)===i);
 rows.push(a);
}
for(let L=1;L<=127;L++){
 const cap=(1n<<BigInt(L))-1n,S=new Set([0n]);
 for(let n=0;n<closed(L);n++){
  for(const w of rows[n])S.add(w&cap);
  if((S.size===L*L-L+2)!==(n+1===closed(L)))throw Error("width "+L);
 }
}
```

This distinguishes the first admissible physical sample window from the count of low-chart cells. It neither forces any prime sign to be active nor estimates a prime wall height.
