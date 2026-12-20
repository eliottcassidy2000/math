# Balanced endpoint panels retain all 128 even Gilbreath lane masks

The [rank-conditioned singleton test](https://github.com/eliottcassidy2000/abstract-structures/blob/da0a2de6eac948b111f3a6c5f273937f57ccbca0/abstract-concepts/gilbreath-prime-lane-phase-query-budget.md) keeps the rank phase but does not fix the composition of either end panel. The [Euler-conditioned boards](littlewood-gilbreath-prime-euler-conditioned-lane-budget.md) have a much stronger hypothesis. Between them, impose just two exact population counts, and keep the start residue as well as rank. Here is the full finite support, not just a lower bound from seven selected pairs.

Set x_i=(p_i>>1) mod 2 for consecutive primes p_0=2,p_1=3,... . For eight lanes and lag 32 let a_j=x_(i+j), b_j=x_(i+32+j) for j=0,...,7. Their XOR is the lane parity vector because the intermediate lag-eight comparisons telescope. Require wt(a)=wt(b)=4. Record i mod 8 and p_i mod 16 (eight odd possibilities). The two population constraints force wt(a XOR b) even.

**Exact finite result.** In every one of the 64 joint rank/residue classes, every even-weight mask occurs on actual consecutive primes with start at most **11,692,937**. All 1,856 witness cells for zero and weight two are present by **8,265,157**. The verification includes all 40 consecutive prime positions of every window. Rank here starts at zero for 2; shifting to an index anchored at 3 simply permutes phases. No Euler-tour constraint is imposed.

## Sharp consequences for reads

In any of those balanced, rank- and residue-marked classes, deciding if all lanes are even costs **seven** named raw reads, fixed or adaptive. Seven determine the eighth by the trusted parity. With six, the zero transcript leaves two unread positions, which support an actual weight-two witness with the same side information. If promised *some* odd lane and allowed to declare an inferred (not directly queried) position, the exact worst case is **six**: after six zero answers both unqueried positions must be odd, but with three unqueried positions any two can be odd, so no safe answer exists.

One wrong raw read changes the picture. Even reading all eight bits once cannot reliably decide zero versus nonzero: an observed singleton can come from either zero or an actual weight-two vector. If all eight raw bits are read once and the caller can add reliable linear XOR reports of the **true** lanes, exactly **three** such reports suffice and are necessary. For bit positions i,j, the all-zero mask and e_i+e_j have a common one-error answer e_i. Thus the reports' eight binary columns must all be distinct, requiring at least three rows. Use the eight distinct three-bit columns. A raw answer of weight 0 is necessarily zero and one of weight at least 2 is necessarily nonzero. A raw singleton is ambiguous only between zero and weight two; the reports are zero in the former case and nonzero in the latter. This is a trusted-side-information result, not a claim that the reports are available without access to the lanes.

## Exact tradeoff if some raw lanes are not read at all

Still allow at most one incorrect raw answer, and require every trusted pooled report to be a linear XOR of the true bits. Suppose s of eight lanes are read once and m=8−s are omitted. For m≥1 the exact number of trusted reports is

    m−1 + ceil(log2(s+1)).

For m=0 it is 3, as above. In decreasing order s=8,7,...,0 these counts are 3,3,4,5,6,6,7,7,7. This is exact for each of the 64 observed fibers because the finite sieve supplies the entire even-parity code.

For the lower bound, denote the report column of an omitted anchor by c₀. The m−1 differences c_j+c₀ for other omitted lanes must be linearly independent; otherwise an even mask supported on omitted lanes has zero reports. In the quotient by their span, the s differences c_i+c₀ for read lanes must be nonzero and distinct. If one is zero, an even mask with exactly one read lane has zero reports; if two coincide, one with exactly two read lanes has zero reports. In either case some raw transcript is within one error of both it and the all-zero mask. Conversely choose the omitted differences as independent basis vectors, and choose distinct nonzero labels for the read coordinates in a complementary space. Any even nonzero mask with zero reports must then occupy at least three read lanes, so cannot be confused with zero after at most one erroneous raw answer.

## Exact replay (Node.js)

```js
const N=12_000_000, n=8, L=32;
const composite=new Uint8Array((N>>1)+1);
for(let p=3;p*p<=N;p+=2) if(!composite[p>>1])
  for(let j=p*p;j<=N;j+=2*p) composite[j>>1]=1;
const ps=[2];
for(let p=3;p<=N;p+=2) if(!composite[p>>1]) ps.push(p);
const masks=new Uint8Array(ps.length-n+1), wt=new Uint8Array(256);
for(let i=1;i<256;i++) wt[i]=wt[i>>1]+(i&1);
let b=0;
for(let i=ps.length-1;i>=0;i--){
  b=((b<<1)|((ps[i]>>1)&1))&255;
  if(i<masks.length)masks[i]=b;
}
const bins=Array.from({length:64},()=>new Uint32Array(256));
for(let i=1;i+L<masks.length;i++){
  const a=masks[i],b=masks[i+L];
  if(wt[a]!==4||wt[b]!==4)continue;
  const row=bins[(i%8)*8+((ps[i]%16-1)>>1)],d=a^b;
  if(!row[d])row[d]=ps[i];
}
let count=0,pairCount=0,full=0,pairs=0;
for(const row of bins)for(let mask=0;mask<256;mask++)if(!(wt[mask]&1)){
  if(!row[mask])throw Error("missing even mask");
  count++;full=Math.max(full,row[mask]);
  if(wt[mask]<=2){pairCount++;pairs=Math.max(pairs,row[mask]);}
}
if(count!==8192||pairCount!==1856||full!==11692937||pairs!==8265157)
  throw Error("cutoff");
```

These are exact finite witnesses, not a recurrence in each rank phase, a result conditioned on the complete Euler observation, or a proof of the integer Gilbreath boundary.
