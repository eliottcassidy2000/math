# The adjacent Gilbreath apexes read different coordinates

Freeze the consecutive-prime half-gap ancestry through 80,420,113 and append positive synthetic half-gaps u and v. Let w=v−u, and write p(x) for the remainder 0 or 1 modulo 2.

At the penultimate (odd) apex, depth **4,692,519**, the exact maximum over all admissible u with v=u+w is
```
max(|w| − 1,173,053, p(|w| − 1,173,053)).
```
Thus the difference alone determines the binary output for every |w| through **1,173,054**, with exact parity-dependent bounds: even w gives 1 through 1,173,054, odd w gives 0 through 1,173,053. No positive *fixed final gap* works uniformly in u at that depth. Conversely, at the even apex, the absolute final gap works, but *no fixed difference* w does. This is exact for this fixed ancestry and does not claim that the synthetic gaps are consecutive-prime gaps.

## Forward sharp height and the change of coordinates

The first forward fold is |v−u|. The remaining folds pair centers c[i],c[i+1] at odd i, where c[i+1]=|c[i]−E[i]| and E is the old right diagonal. Apply [Euclid's paired reverse-triangle estimate](https://github.com/eliottcassidy2000/math/blob/e1cc0c6047d5cb21ff7ce85e63829295b55a8d8d/research/euclid-gilbreath-unread-penultimate-exact-height-envelope.md): for input x a pair outputs at most |x−E[i]|, and its output parity is x−E[i] modulo two.

Put W=sum of odd-indexed E through the odd apex. Start the upper envelope at the least integer Y ≥ max(|w|,W) of parity |w| and subtract each odd-slot charge. At a nonbinary slot, the remaining budget is at least twice that charge: all nonbinary slots lie in the first 15, where every charge is at most 6, while the entire suffix contains over a million ones. At a binary slot with charge 1 and bound 1, parity forces input 1. These two facts keep the upper envelope valid. For |w|≤W+1 the result is forced by parity. Otherwise take u≥M+|w|+1, where M=2,345,738 is the total old charge. Every pair attains equality and every charge subtracts without crossing zero, giving |w|−W. The even row uses even-slot charges instead and has W_even=1,172,685. The two unit-target radii sum to **W + W_even + 2 = M+2**, the envelope's sharp penultimate cutoff. The finite [Pascal-Hankel edge](https://github.com/eliottcassidy2000/math/blob/68de46b4a7214baaf1c268cc06d82bb6321b1dd9/05-knowledge/results/hadamard_cusp_hankel_zero_multiplicity_pascal_model_20261211.md) motivates retaining the full boundary, [Young staircases](https://github.com/eliottcassidy2000/math/blob/83ad66be0d84e132a8e54696b25556fa5bc820a5/05-knowledge/results/staircase_source_sink_s164.out) suggest keeping the border coordinate marked through refinement, and [directed interval-tournament co-occurrence](https://github.com/eliottcassidy2000/math/blob/fcfe141f76226fd11f774a3b4a24a98ace0f0b97/01-canon/theorems/THM-143-general-co-occ-linearity.md) similarly separates a displacement observable from absolute vertex labels.

At odd depth every inverse band has positive slope in u, so fixed v eventually leaves them all. At even depth every band's slope is even, so v=u+w eventually leaves them all. The slope claim for targets 0 and 1 follows from the computation below and its [even counterpart](https://github.com/eliottcassidy2000/math/blob/e15b9fd58dea445f6dcc6b21a9804e3d5da74011/research/cauchy-gilbreath-full-apex-unbounded-unread-penultimate-parity.md).

## Sharp multiplicity cutoff at every height on the odd row

For any h≥2 and u≥M+h+2, **exactly 4,692,520** values of v give height h. At the immediately preceding u=M+h+1, exactly **1,375,051,397,220** do, independently of h. Thus M+h+2 is the sharp eventual cutoff for every h≥2, not merely a sufficient one. For targets 0 and 1 separately the eventual counts are 1,376,361,802,287 and 1,376,364,148,547.

To see this, take the sublevel set 0≤height≤h with parity h. For u≥M+h+2 all centers are c[i]=u−P[i], where P is the old prefix sum. Reverse the last fold to obtain the band centered at c[last] of radius h. Pair back at even indices i with second center c[i+1]. The active band entering a pair is centered at c[i+2] with radius h plus the unused odd charges. The [Weil reverse-band construction](https://github.com/eliottcassidy2000/math/blob/6c6d19d28c6f239d8b2528dd84544d64d628ba6f/research/weil-gilbreath-two-gap-bands-to-the-last-odd-row.md) emits one higher band, and increases the active radius by E[i+1]. The local proof works at the stated cutoff: the active minimum is at least 2 plus the even-charge suffix from i+2, which exceeds E[i]. An escaped band's minimum exceeds c[i] by at least 4−E[i]−E[i+1] plus the even-charge suffix from i+4. The replay checks both bounds, and the active radius update E[i+1]≤radius+1, at h=0. For general h the separation bounds only improve and the radii are larger. All bands are disjoint and have slopes 1,3,…,4,692,519. Write L0=1,376,361,802,287 and k=2,346,260. There are k bands, each gaining one point per increment of h, hence the sublevel count is L0+kh. Subtract h−2 to get 2k.

At u=M+h+1 the last center is h+1. As in [Littlewood's parity envelope](https://github.com/eliottcassidy2000/math/blob/88f47a3cfb9e9809be760ca99427039eebc3853c/research/littlewood-gilbreath-full-apex-two-gap-exact-envelope.md), each nonfinal center is at most one plus its remaining center sum. The upper endpoint T+h therefore follows subtraction without being overtaken by a reflection (for h=0 use parity rounding). At the last fold the upper endpoint before folding is (h+1)+h and the minimum is 1, attained by v=T−(h+1)+1. Thus the full matching parity interval through T+h stays within height h. Above it subtraction gives more than h. Since T+h is even at the boundary, its size is (T+h)/2. Increasing h by one at this boundary adds k marks to that size. The lower sublevel h−2 is already in the sparse band regime and also adds k marks, so their difference is constant. Extrapolating the dense count to h=0 gives 2,751,408,506,987, hence the constant is 2,751,408,506,987−L0+2k = 1,375,051,397,220. This contrasts with [the even-row high-height count](https://github.com/eliottcassidy2000/math/blob/e084027cd6931aa776aea6393c8a4b989f651d3c/research/littlewood-gilbreath-even-apex-zero-bands-sharp-threshold.md#every-higher-apex-height-has-the-same-finite-multiplicity), which has one extra endpoint.

```js
const p0=80420113,D=174,limit=p0,S=new Uint8Array((limit>>1)+1);S[0]=1;
for(let p=3;p*p<=limit;p+=2)if(!S[p>>1])
  for(let n=p*p;n<=limit;n+=2*p)S[n>>1]=1;
let g=new Uint8Array(4800000),N=0,last=3;
for(let p=5;p<=limit;p+=2)if(!S[p>>1]){
 let h=(p-last)/2;if(h>255)throw Error(h);g[N++]=h;last=p;
}
if(N!==4692519||last!==p0)throw Error("endpoint");
let L=[],q=N;
for(let d=0;d<D;d++){
 L.push(g[q-1]);for(let i=0;i<q-1;i++)g[i]=Math.abs(g[i]-g[i+1]);q--;
}
if(L.slice(16).some(x=>x>1)||g.subarray(0,q).some(x=>x>1))throw Error("binary left side");
const head=L.slice(0,16),sum=head.reduce((a,b)=>a+b,0);


let a=g.subarray(0,q); a.reverse();
for(let k=1;k<q;k*=2)for(let j=k;j<q;j+=k*2)for(let i=j;i<Math.min(j+k,q);i++)a[i]^=a[i-k];
const B=new Uint8Array(N); B.set(L);B.set(a,D);


const n=N,M0=B.subarray(0,N-1).reduce((a,b)=>a+b,0);
let R=0,odd=0,even=0,P0=0,pCount=0,total=0,sP=0;
for(let j=0;j<n;j++){sP+=P0;if(j)pCount+=P0&1;if(j<n-1){P0+=B[j];if(j&1)odd+=B[j];else even+=B[j];}}
let eTail=0;
for(let i=n-3;i>=0;i-=2){
 if(i+2<n-1)eTail+=B[i+2];
 if(B[i+1]>R+1)throw Error(['zero radius',i]);
 if(2+eTail<=B[i])throw Error(['small active',i]);
 if(i+4<n&&4-B[i]-B[i+1]+eTail-(i+2<n-1?B[i+2]:0)<=0)throw Error(['escaped',i]);
 R+=B[i+1];total+=R-B[i+1]+1;
}
total+=R+1;
if(M0!==2345738||odd!==1173053||R!==odd||total!==1376361802287||Math.min(pCount,n-1-pCount)<=R+2)throw Error({M0,odd,even,R,total,pCount});
const k=(n+1)/2, dense0=(n*(M0+1)-sP)/2;
if(dense0!==2751408506987||dense0-total+2*k!==1375051397220)throw Error('sharp height count');
const out={n,M0,odd,even,R,total,pCount,other:n-1-pCount,dense0};console.log(out);

```
