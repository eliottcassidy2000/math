# Gilbreath’s 2,450-gap certificate: exact mixed raw-read budget

[Littlewood's thirty-two-layer cooling proof](https://github.com/eliottcassidy2000/math/blob/ebc5cf8be0be66e700b9ecfec3f3f38f648946fb/research/littlewood-gilbreath-2450-terminal-gaps-32-layers.md) handles arbitrary positive synthetic half-gaps through 8,192 after the anchor 80,420,113. It gives the original prime-2 wall with no raw reads. This note asks for the separate **normalized apex**, with either individual odd endpoint residues mod 4 or individual half-gap parities, not arbitrary parity pools. It extends the [endpoint-only budget](https://github.com/eliottcassidy2000/math/blob/f86f6415fb5ce1e559df04562a22f53ef366d0b8/research/heraclitus-gilbreath-1497-appends-one-endpoint-sharp-budget-curve.md) and allows mixing the two coarse languages.

Put k=1497+q, 1≤q≤953. Then the sharp clean query counts, even adaptively, are
```
  endpoints only:  2^popcount(q)
  endpoints or half-gaps:  2^(popcount(q) − (q is odd)).
```

| budget | max width with endpoints only | max width allowing either read |
|---:|---:|---:|
| 1 | 1497 | 1498 |
| 2 | 2009 | 2010 |
| 4 | 2265 | 2266 |
| 8 | 2393 | 2394 |
| 16 | 2425 | 2426 |
| 32 | 2441 | 2442 |
| 64 | 2449 | 2450 |
| 128 | 2450 | 2450 |

At full width, exactly 64 clean mixed reads suffice. A fixed bank that tolerates one **announced erasure** instead needs exactly 192 distinct reads. No bank of these raw queries without repeats can tolerate one **unannounced error**, even at full information.

## Boundary and read proof

Let e_i be the parity of the first i appended half-gaps (e_0=0); an endpoint residue gives e_i and a half-gap parity gives e_(i−1)+e_i. These are bits in an affine version of the endpoint indexing; any assignment of e_1,…,e_k is possible using positive gaps 1 or 2. Cooling makes the normalized apex a known constant plus a linear form in these bits. The relevant selected gap indices are the submasks of N+k−1, N=4,692,519, restricted to appended positions. As in the previous note, D=N+1497 is the start of a 2048-block with even high index; the preceding 2048-block has odd high index and supplies no selected appended positions. In the final block the low masks are precisely the submasks of q−1, grouped into runs of length 2^v₂(q). A run contributes its two boundary endpoint bits. Call their union T.

Every adaptive transcript determining a linear form on independent bits must contain queries spanning that form: otherwise an annihilating input difference preserves the transcript and changes the output. Thus fixed-support linear lower bounds apply even to clean adaptive reading. For even q, every two distinct members of T are at distance at least 2 in endpoint order: selected runs and their intervening gaps each have length at least 2. Each physical query therefore touches at most one terminal, giving lower bound |T| matched by individual endpoint reads. For odd q each run is a singleton, so reading the selected gaps gives |T|/2 queries, optimal since no query involves more than two terminals.

For completeness only widths k≤1497 need checking for the top of the one-read column. One endpoint suffices iff the selected appended set is one run starting at the anchor, k≤2^v₂(N+k); one gap suffices iff just the final appended gap is selected. The beginnings of the two tables therefore cannot exceed the demonstrated maxima. Higher budgets are direct maximizations over q≤953.

## Exact erasure and lie budget at 2,450

Now q−1=952 is divisible by 8; selected gap positions therefore differ by at least eight. The 128 terminals are in 64 isolated consecutive pairs. Interpret each allowed query as an edge: endpoint query 0–i, gap query (i−1)–i. No edge meets terminals in two different pairs. Correctness after a known erasure requires read-degree ≥2 at every terminal (flip just that endpoint bit). Each consecutive pair has only one internal read, so it needs at least three edges meeting the pair; add over the 64 pairs. Read the selected half-gap and both endpoints in every pair to attain 192. If the direct reading is erased, XOR the endpoint reads, and otherwise keep the direct reading. This is a fixed-bank erasure theorem, not a lower bound for adaptive rereading. For a silent error, flipping only the final endpoint toggles the target but changes only the final gap and endpoint reads. Thus two different inputs admit an identical reported transcript after at most one lie each, even when every distinct raw query is available.

## Replay

```js
const N=4692519,R=[];
for(let k=1;k<=2450;k++){
 const d=N+k-1,sel=i=>i>=1&&i<=k&&((N+i-1)&d)===N+i-1;
 let T=[];for(let i=1;i<=k;i++)if(sel(i)!==sel(i+1))T.push(i);
 const U=new Set(T);let p=[0,Infinity];
 for(let i=k;i>=1;i--){
  let q=[Infinity,Infinity];
  for(let a=0;a<2;a++)for(let b=0;b<2;b++)
   q[a]=Math.min(q[a],p[b]+a+((U.has(i)?1:0)^a^b));
  p=q;
 }
 R.push([k,T.length,Math.min(...p)]);
 if(k===2450&&(T.length!==128 || T.filter(x=>!U.has(x-1)).length!==64))throw Error("full bank");
}
const rows=Array.from({length:8},(_,j)=>[1,2].map(i=>R.findLast(x=>x[i]<=2**j)[0]).join("/"));
if(rows.join()!=="1497/1498,2009/2010,2265/2266,2393/2394,2425/2426,2441/2442,2449/2450,2450/2450")throw Error("budget");
```

The full binary cooling and the original prime-2 wall are inherited finite claims; the above does not bound genuine prime gaps or establish the infinite wall.
