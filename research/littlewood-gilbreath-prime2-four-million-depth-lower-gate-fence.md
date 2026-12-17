# A finite prime anchor forces 16,024 odd drivers beyond depth four million

For *every* later actual consecutive-prime right edge after the prime **150,183,433** (including that endpoint), there are at least **16,024 odd half-gap drivers at depths ≥4,194,304**. There are still 7,936 at depths ≥4,210,688. The anchor proof uses only earlier prime gaps, so is insensitive to how the prefix is completed.

In the [rooted gap-hole criterion](https://github.com/eliottcassidy2000/math/blob/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a/research/gilbreath-leading-one-exact-gap-hole-criterion.md), no driver with index <4,194,304 can dominate if its height is ≤16,025. This is a higher-depth complement to the [32,253-unit total budget](https://github.com/eliottcassidy2000/math/blob/10531a770e9b2fc5fafb480c350ea743ef6c7016/research/littlewood-gilbreath-rooted-ceiling-32253-aligned-anchor.md) and the earlier [projection-rank fence](https://github.com/eliottcassidy2000/math/blob/4c88dabf099dc34fc8a526c43155972a9c73d2fc/research/gilbreath-prime2-aligned-parity-rank-deep-driver-fence.md). No all-depth or actual next-gap bound follows.

| Inclusive depth | Odd drivers guaranteed beyond it |
|---:|---:|
| 4,194,304 | 16,024 |
| 4,198,400 | 13,987 |
| 4,202,496 | 11,964 |
| 4,210,688 | 7,936 |
| 4,218,880 | 3,905 |
| 4,222,976 | 1,920 |

## Cancel the entire shallow part with two slices

Let c_k be the parity of right-edge driver k. For a power of two M, the low-digit Pascal transform of the reversed anchored gap parities in an aligned block [qM,qM+M−1] has output at u equal to the XOR of c_(vM+u) over masks v contained in q. This is the carry-free inverse Pascal law.

Choose a power of two J and put D=JM. The anchored segment of reversed gaps has length 2D+2M−1. It contains a first aligned block beginning less than M entries from its start, plus two aligned blocks beginning D and 2D entries later. Their high addresses are q,q+J,q+2J. Among the two successive pairs choose the one whose first address has the J-bit zero: adding J to it sets that bit with no other change. XOR the two low-digit transforms. Every surviving term now has a high mask that contains the J-bit, so its driver index is at least D+u. Different u have disjoint indices. One need not know which of the two pairs the endpoint uses: compute the minimum over both pairs and all M offsets in the anchor.

Here M=32768, J=128, D=4194304. Compared with a tall full-rank matrix, only three narrow portions of the actual prefix are stored. The lower bound can be aimed at depth D without having to sweep D possible offsets: only the M possible alignments of the first block occur, and the choice of pair handles the high-bit carry.

## Exact replay

Each adjacent pair of anchor strips is XORed and scanned using the packed sliding Pascal transform. Several alignments are rechecked from scratch against the literal subset transform. The three strips come from actual consecutive half-gaps beginning at prime 3; the sieve is stopped once the final required prime is read.

```js
const deep=(M,D,X)=>{
const N=2*D+2*M-1,S=new Uint8Array((X>>>4)+1);
const marked=x=> (S[x>>>4]>>>((x>>>1)&7))&1;
for(let p=3;p*p<=X;p+=2)if(!marked(p))for(let j=p*p;j<=X;j+=2*p)S[j>>>4]|=1<<((j>>>1)&7);
const bits=Array.from({length:3},()=>new Uint8Array(2*M-1));let k=0,last=3;
for(let p=5;p<=X&&k<N;p+=2)if(!marked(p)){
 const a=Math.floor(k/D),r=k-a*D;
 if(r<2*M-1)bits[2-a][2*M-2-r]=((p-last)/2)&1;
 last=p;k++;
}
if(k<N)throw Error("increase X");
const pop=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
function extend(A){for(let s=1;s<A.length;s*=2)for(let j=0;j<A.length;j++)if(j&s)A[j]^=A[j^s];return A;}
function run(g){
 const A=extend(g.slice(0,M)),W=new Uint32Array(M/32);A.forEach((a,i)=>W[i>>>5]|=a<<(i&31));
 const t=[0,M/8,M/4,M/2,3*M/4,7*M/8], Q=W.length;
 const min=t.map(()=>[Infinity,-1]);
 for(let s=0;s<M;s++){
  let n=0;let z=t.length-1;
  for(let j=Q-1;j>=0;j--){n+=pop(W[j]);if(j*32===t[z]){if(n<min[z][0])min[z]=[n,s];z--;}}
  if(s%4093===0||s===M-1){let B=extend(g.slice(s,s+M));for(let i=0;i<M;i++)if(B[i]!==((W[i>>>5]>>>(i&31))&1))throw Error("shift");}
  if(s===M-1)break;
  const hi=((W[Q-1]>>>31)^g[s]^g[s+M])&1;
  for(let j=0;j<Q-1;j++)W[j]^=(W[j]>>>1)|(W[j+1]<<31);
  W[Q-1]=(W[Q-1]^(W[Q-1]>>>1))&0x7fffffff | hi<<31;
 }
 return min;
}
return {M,D,N,last,profiles:[0,1].map(j=>run(bits[j].map((v,i)=>v^bits[j+1][i])))};
};
if(JSON.stringify(deep(32768,4194304,165000000))!=="{\"M\":32768,\"D\":4194304,\"N\":8454143,\"last\":150183433,\"profiles\":[[[16024,15905],[13987,12452],[11968,12452],[7946,32072],[3905,25567],[1920,30513]],[[16027,12443],[13991,24469],[11964,21132],[7936,26432],[3923,846],[1926,26432]]]}")throw Error("depth anchor");
```
