# A finite prefix certifies infinitely many actual Gilbreath antidiagonals, with named depth phases

This makes the [unbounded odd-count theorem](https://github.com/eliottcassidy2000/math/commit/34883f3ccd04a9ab1f7975617e852689b7b9403a) quantitative with finite, permanent certificates. Only the listed initial prime endings are used: even arbitrary later endings cannot invalidate the certificate.

## Aligned block projection

Write b_i=(p_i−1)/2 mod 2 for the odd primes, starting at 3. For n normalized half-gaps let c_d be the binary Pascal transform of b_n,b_(n−1),...,b_0. Right-antidiagonal parity at depth t is c_(t+1)+1[t=0]. Inverting the Pascal transform gives
```
b_(n−u) = XOR{ c_d : d submask of u }.
```
Fix dyadic B, and restrict the reverse input addresses u to an aligned block Bq+s, 0≤s<B. The high bits of every address in the block are q. Taking just the length-B Pascal transform of this block gives the exact projection
```
z_i = XOR{ c_d : d mod B=i, floor(d/B) submask of q },   0≤i<B.
```
Indeed restriction separates the high Lucas test and the low Lucas test; transforming in the low bits inverts the latter. In any set of projected phases I, every nonzero z_i requires a distinct original source in that phase. This is a lower bound on individual parity sites, not just an ambiguous average.

If n≥2B−2, among the reverse addresses corresponding to the first 2B−1 raw endings there is a length-B aligned block: possible starts form B consecutive integers. In forward raw order its start is one of 0,...,B−1. Thus a scan of just B consecutive length-B ending windows in that fixed prefix supplies rigorous lower bounds on all later right-antidiagonals, simultaneously in every phase class {t : (t+1) mod B in I}. For the normalized half-gap convention subtract at most two from a phase bank containing both residues 0 and 1, one if it contains just one, and zero if neither. These account for c_0, which does not name a cell, and the depth-zero toggle at c_1.

One can keep several high address bits marked while summing complete panels: write B=H*2^k with H dyadic and XOR the 2^k successive H-panels in a length-B candidate block before inverting its low Pascal transform. Only the sources whose depth label has all k middle bits equal to one survive. This is the last H residues of B, and follows as a special case of the exact projection above. More generally, sum panels over any submask set to recover the corresponding coefficient block. This is the same marked-transport principle as in the matrix/tournament seam: read the low index after keeping high-fiber registration until the sum.

## What it cannot certify

These are periodic phase bands, not one contiguous moving range of depths comparable to n. The bound is constant once one early prefix is fixed. It never says odd cells have height 1. To use the [growing-wheel paper's completeness argument](https://arxiv.org/html/2612.17568v1#S10) on actual primes, one still needs sufficient odd entries in the required sub-band, together with control of integer heights there. The earlier compactness result supplies unbounded actual whole-edge counts independently of the finite census.

## Verified finite certificate

At B=65,536, the first 131,071 odd primes end at 1,742,537. The least reversed Pascal Hamming weight among the B windows is 32,253 at forward start 51,376 (zero-based). Thus every actual right antidiagonal with n≥131,070 gaps has at least **32,251 odd cells**, even under arbitrary odd increasing continuations of the verified prefix.

For the eight 8,192-wide bins of (t+1) modulo 65,536, the projected minima are 3911, 3914, 3894, 3904, 3904, 3912, 3902, 3901; subtract two from the first only. Joint bounds for the last half and last quarter are 16,013 and 7,927, via complete-panel projection. At B=16,384, the prefix through prime 386,093 already certifies 7,939 odd cells for every n≥32,766. The small exact enumeration tested 48,750 tape/phase-mask inequalities; twenty independent direct-transform checks confirm all eight-band and total minima at their listed minimizing witnesses.

```js
const lim=2400000,sieve=new Uint8Array((lim>>1)+1),ps=[];
for(let p=3;p*p<=lim;p+=2)if(!sieve[p>>1])for(let j=p*p;j<=lim;j+=2*p)sieve[j>>1]=1;
for(let p=3;p<=lim&&ps.length<131071;p+=2)if(!sieve[p>>1])ps.push(p);
if(ps.length!==131071)throw Error('prime cap');
const raw=ps.map(p=>p>>1&1);
function pop(x){x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
function px(x){x^=x<<1;x^=x<<2;x^=x<<4;x^=x<<8;x^=x<<16;return x;}
function bandScan(B,L){
 const W=B>>>5,H=B/L;let old=new Uint32Array(W),next=old.slice();
 const mm=Array(L).fill(H+1),idx=Array(L).fill(-1),count=new Uint32Array(L);let min=B+1,at=-1;
 for(let n=0;n<2*B-1;n++){
  const v=raw[n];let c=0,total=0;count.fill(0);
  for(let j=0;j<W&&j<=(n>>>5);j++){
    const x=px(old[j])^-c;
    const y=next[j]=((x<<1)|c)^-v;c=x>>>31;
    if(n>=B-1){const w=pop(y);count[Math.floor((j<<5)/H)]+=w;total+=w;}
  }
  let tmp=old;old=next;next=tmp;
  if(n>=B-1){
   if(total<min){min=total;at=n-B+1;}
   for(let i=0;i<L;i++)if(count[i]<mm[i]){mm[i]=count[i];idx[i]=n-B+1;}
  }
 }
 return {B,L,H,mm,idx,min,at,last:ps[2*B-2]};
}
function directCheck(a){for(const s of [...a.idx,a.at]){const v=raw.slice(s,s+a.B).reverse();for(let k=1;k<a.B;k<<=1)for(let i=0;i<a.B;i++)if(i&k)v[i]^=v[i^k];const band=[];for(let j=0;j<a.L;j++)band.push(v.slice(j*a.H,(j+1)*a.H).reduce((q,x)=>q+x,0));if(s===a.at&&band.reduce((q,x)=>q+x,0)!==a.min)throw Error('total witness');for(let j=0;j<a.L;j++)if(s===a.idx[j]&&band[j]!==a.mm[j])throw Error('band witness');}}
const A=bandScan(65536,8),B2=bandScan(16384,8);directCheck(A);directCheck(B2);console.log(JSON.stringify({A,B2}));
```
