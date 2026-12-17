# Dyadic cold-tail windows are a two-window Pascal distance

The [packed integer audit](https://github.com/eliottcassidy2000/math/blob/8dbcd193f68d1d90267ef5d81b87a40ed8351147/research/gilbreath-actual-prime-reset-packed-pascal-tail.md) separates the hot carry from binary drivers. The [sparse Lucas audit](https://github.com/eliottcassidy2000/math/blob/67040f0a1dd42b9ad4d14b7109757e3bdee1d060/research/gilbreath-actual-prime-reset-sparse-lucas-audit-through-ten-million.md) makes it possible to count cooling opportunities deep on the exact prime-2 edge without recomputing any earlier integer cells. Here is an exact closed formula at a power-of-two address, with a scan of actual prime windows.

Index the odd primes from zero, P_0=3, and put s_j=(P_j−3)/2 mod 2. Let b_i(n) be the parity of the half-height at right-edge order i of the prefix ending at P_n; take i≥1 and n≥i, so this cone contains only odd primes. For D a power of two and 1≤L≤D, let A and B be the backwards length-L prime-ending words at n and n−D, and let (Z_L a)_u=Σ_(v⊆u)a_v over F₂, for 0≤u<L. Then

    (b_(D+u)(n))_(0≤u<L) = Z_L(A+B).

Over F₂, absolute difference reduces to addition and (1+X)^(D+u)=(1+X^D)(1+X)^u. This splits the whole high-order block into two source windows with lag D. The Pascal map on the initial segment of any length L is invertible: unit lower triangular (indeed involutive, since every strict intermediate Boolean interval has even size). Consequently a zero run starting at D, truncated at length D, is exactly a matched backwards word at that lag. More generally the count of odd half-heights is the Hamming distance between Z_L A and Z_L B, not the raw Hamming distance between A and B. A mismatch at a single address v gives 2^(log₂ L−popcount(v)) ones when L is dyadic; the address cannot be discarded.

For three windows at n,n−D,n−2D, the transformed pair-differences obey the exact triangle identity: block D at n XOR block D at n−D equals block 2D at n (when all addresses exist). Their three Hamming distances satisfy the triangle inequalities. This is a direct cut relation on the three marked windows, not an independence model for nearby prime residues. The [curried Pascal atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) supplies the geometric-to-binary transform, and the [Bott/Fermat clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/README.md) suggests keeping the dyadic lag as a separate address rather than letting parity identify its arithmetic origin.

## Actual cooling interpretation

Whenever the old drivers in the block are binary, a carry v>1 drops by one at each 1 until it reaches 1. Thus a block with exactly H ones accepts every nonnegative integer entering carry up to H+1, and no larger one can leave it cold. This applies to **any** appended endpoint whose carry enters the same authentic block, not just the actual next prime. Further folds stay cold only where the old drivers stay binary. The [100-million integer audit](https://github.com/eliottcassidy2000/math/blob/f4f2493fb21eddb539c446073f8fcc14b427bd0f/research/gilbreath-actual-prime-sparse-lucas-audit-through-fifty-million.md) bounds the hot head by 174, so all the deep blocks below (D≥256) are binary throughout that census. The parity formula itself does not need that hypothesis.

## Sharp measurements through 99,999,989

For every available right-edge block with power-of-two start D≥256 and authentic odd-prime endpoint below 100 million, the longest zero prefix was **28**, at D=2048 and terminal prime 62,345,729. The corresponding two matching mod-4 source windows run from 62,309,581 through 62,309,977 and from 62,345,317 through 62,345,729 (consecutive primes within each window).

| Available block size | Exact minimum number of ones | Number of attaining blocks |
|---:|---:|---:|
| 32 | 2 | 8 |
| 64 | 11 | 3 |

The three minimum 64-blocks have (D,terminal prime) equal to (2048,38,231,549), (16384,50,513,921), and (65536,69,670,649). Thus **any entering carry ≤12 cools inside every scanned 64-block**, and 12 is sharp for that universal finite assertion: entering one of these minimizing blocks with height 13 leaves height 2. No claim is made that a genuine prime append actually enters with one of these worst heights, or that all runs at arbitrary (not power-of-two) starts have the same bounds. The replay uses an odd sieve and a two-word Pascal transform, and checks the extremizing blocks independently by scalar Lucas reads, plus ordinary integer differences at D≤2048.

The unresolved all-height task becomes an arithmetic restriction on transformed distances of separated prime-ending windows, together with a bound on the last nonbinary driver. This measurement does not prove either restriction for arbitrary N and does not resolve Gilbreath.

```js
const N=100000000,C=new Uint32Array((N>>>6)+1),P=new Uint32Array(6000000),B=new Uint8Array(6000000);let used=0;
for(let p=3;p*p<N;p+=2)if(!(C[p>>>6]&(1<<(p>>>1))))for(let q=p*p;q<N;q+=2*p)C[q>>>6]|=1<<(q>>>1);
for(let p=3;p<N;p+=2)if(!(C[p>>>6]&(1<<(p>>>1)))){P[used]=p;B[used++]=((p-3)>>>1)&1;}
if(used!==5761454)throw Error("prime count "+used);
const Z=x=>{x^=(x&0x55555555)<<1;x^=(x&0x33333333)<<2;x^=(x&0x0f0f0f0f)<<4;x^=(x&0x00ff00ff)<<8;return x^((x&65535)<<16)};
function pop(x){x-=((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24}
let max=0,rec=[],counts=0,total=0,min32=33,min64=65,at32=[],at64=[],dist32=Array(33).fill(0),dist64=Array(65).fill(0);
for(let D=256;D<used;D*=2){
 let s=0,lo=0,hi=0;
 for(let n=D;n<used;n++){
   const x=B[n]^B[n-D];
   s=x?0:s+1; hi=(hi<<1)|(lo>>>31);lo=(lo<<1)|x;
   if(s>max){max=s;rec=[D,n,P[n-D-s+1],P[n-s+1],P[n-D],P[n]];}
   if(s>=16)counts++;
   if(n<D+31)continue;
   const z=Z(lo),u=pop(z),v=u+pop(Z(hi)^z);total++;
   dist32[u]++;
   if(u<min32){min32=u;at32=[[D,n,P[n]]]}else if(u===min32&&at32.length<20)at32.push([D,n,P[n]]);
   if(n<D+63)continue;
   dist64[v]++;
   if(v<min64){min64=v;at64=[[D,n,P[n]]]}else if(v===min64&&at64.length<20)at64.push([D,n,P[n]]);
 }
}
function literal(D,n,L){
 if(D>2048){let count=0;for(let i=D;i<D+L;i++){let v=0,j=i;for(;;){v^=B[n-j];if(!j)break;j=(j-1)&i}count+=v;}return count;}
 const a=Array.from(P.slice(n-D-L+1,n+1));let count=0;
 for(let i=1;i<D+L;i++){for(let j=0;j<a.length-i;j++)a[j]=Math.abs(a[j+1]-a[j]);
 if(i>=D){const v=a[a.length-1-i]/2;if(v!==0&&v!==1)throw Error("witness not cold");count+=v;}}
 return count;
}
if(P[used-1]!==99999989||max!==28||rec[0]!==2048||rec[1]!==3692949||
   total!==78032993||min32!==2||min64!==11||dist32[min32]!==8||dist64[min64]!==3||
   literal(2048,3692949,28)!==0||
   at32.some(([D,n])=>literal(D,n,32)!==2)||
   at64.some(([D,n])=>literal(D,n,64)!==11))throw Error("census");
console.log({count:used,last:P[used-1],max,rec,counts,total,min32,at32,min64,at64,extremeCounts:[dist32[min32],dist64[min64]]});
```
