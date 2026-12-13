# Exact short-batch comparison cost for the Gilbreath wall

Start from the [marked K4 XOR chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-four-tournament-xor-contact.md) and [Hardy's exact long-batch result](https://github.com/eliottcassidy2000/math/commit/3ab349860591deccf828b1f05d22ea6176cbd3fa). Work in that note's model: freely variable cap-two parity-zero episode wall flags, queried by pairwise XOR, and m consecutive contact parities to recover. Reverse the indexing if necessary and use the m rows of Δ^r over F2 on n=r+m time slots.

Write r=Q+s with Q the largest power of two at most r, 0≤s<Q. If n≤2Q, the exact minimum number of comparisons, adaptive or not, is
```
|A|,   A = [0,m−1] + Sub(s),
```
where Sub(s) is the set of binary submasks. For n≥2Q, Hardy's formula n−Q applies; the answers agree at 2Q. If s=0, the formula is n−Q for every m.

## Factor through a marked dyadic pairing

Over F2, Δ^(Q+s)=(1+E^Q)(1+E)^s. Thus the m contact readings use just the named XORs y_i+y_(i+Q) for i in A; each such comparison reads both matching time slots in the marked chart. There is no overlap between the two banks because A⊂[0,m+s−1]⊂[0,Q−1]. In the matrix of requested parities, those pairs have identical nonzero column vectors, all other slots have zero columns. Nonzero follows from the definition of A: for a fixed row and named slot there is at most one submask. This proves the upper bound.

For the lower bound, at any successful adaptive transcript each of the 2|A| active slots must have been queried at least once. Otherwise flip just that slot; the whole transcript is unchanged, while at least one of the requested parities changes. A comparison touches at most two slots, giving |A|. In particular, every optimal transcript pairs the active slots into equal-tag twins (not necessarily the original prescribed twins if some tags coincide); it uses no zero-tag slot.

Nothing in this short-window argument requires a consecutive window of requested offsets. Any subset of offsets within the first Q−s outputs has optimal cost equal to the size of its Minkowski sum with Sub(s), for the same reason.

## Explicit threshold

For s>0, the consecutive gaps g in the sorted submask list satisfy
```
|A| = m + sum_g min(m,g).
```
The gap at the binary carry into set bit j has size 2^j−(s mod 2^j) and appears 2^popcount(s >> (j+1)) times: all higher selected bits are free and all lower selected bits reset from 1 to 0. The gap sizes are nondecreasing as the carry index runs through the set bits (subtract consecutive values and use the sum of intervening binary places). If R is the top set bit's power of two in s, the maximum gap is 2R−s. Consequently the long formula n−Q becomes valid already at m=2R−s and is strictly too large below it. For r=12, Q=8 and s=4: the first four batch costs are 2,4,6,8, because Sub(4)={0,4}. For r=13, Q=8 and s=5: the costs are 4,6,8 for batches of lengths 1,2,3. This describes the price of reading flags once the cap-two hypothesis is assumed; it is not evidence the prime wall satisfies the cap.

## Replay

66 small cases against exhaustive zero-sum partition optimization (whose connection to pair graphs is in Hardy's note); 10,795 structural paired-bank cases through r,m≤256.

```js
const sub=r=>{let a=[];for(let s=r;;s=(s-1)&r){a.push(s);if(!s)return a;}};
const lg=r=>31-Math.clz32(r);
function opt(r,m){const Q=2**lg(r),s=r-Q;if(!s||r+m>=2*Q)return r+m-Q;let C=m;for(let j=0;j<=lg(s);j++)if(s&(1<<j))C+=2**(s.toString(2).slice(0,-(j+1)).replace(/0/g,'').length)*Math.min(m,2**j-(s%(2**j)));return C;}
let partitions=0,packed=0;
for(let r=1;r<=256;r++)for(let m=1;m<=256;m++){
 const Q=2**lg(r),s=r-Q,n=r+m;
 if(s&&n<=2*Q){
  const A=new Set(sub(s).flatMap(b=>Array.from({length:m},(_,i)=>b+i)));
  if(A.size!==opt(r,m))throw Error([r,m,A.size,opt(r,m)]);
  const tag=Array(n).fill(0n);
  for(let i=0;i<m;i++)for(const b of sub(r))tag[i+b]^=1n<<BigInt(i);
  if(tag.filter(x=>x!==0n).length!==2*A.size||Array.from(A,i=>tag[i]===tag[i+Q]).includes(false))throw Error('twins');
  packed++;
 }
 if(n<=12){
  const N=1<<n,tag=Array(n).fill(0),x=Array(N).fill(0),F=Array(N).fill(-Infinity);F[0]=0;
  for(let i=0;i<m;i++)for(const b of sub(r))tag[i+b]^=1<<i;
  for(let S=1;S<N;S++){const b=S&-S;x[S]=x[S^b]^tag[Math.log2(b)];}
  for(let S=1;S<N;S++){const b=S&-S;for(let T=S;T;T=(T-1)&S)if((T&b)&&!x[T])F[S]=Math.max(F[S],1+F[S^T]);}
  if(n-F.at(-1)!==opt(r,m))throw Error([r,m,n-F.at(-1),opt(r,m)]);
  partitions++;
 }
}
console.log({partitions,packed});

```
