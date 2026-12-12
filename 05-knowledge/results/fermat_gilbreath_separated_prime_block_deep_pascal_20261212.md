# Separated prime blocks permanently certify deep Gilbreath folds

**Proved finite-to-infinite transfer on actual prime prefixes.** Taking differences between *separated* marked Pascal reads forces witnesses at deep orders that a single observed block cannot see. This strengthens [Ramanujan's single-block weight certificate](https://github.com/eliottcassidy2000/math/commit/61ff5c2050b6623e8e7b6edcccad9f8381acd6b9) in depth while making no assumption about integer binary entry. The transfer remains valid even if all unseen mod-4 residues are arbitrary.

## Depth from cancellation of low coefficients

Let x be the chronological word of raw bits (p−1)/2 mod 2 for odd primes. For any given endpoint reverse x to a word u. Let y=P u be its binary Pascal transform: u_i=Σ_(j⊆i) y_j, where ⊆ is containment of set bits and sums are over F_2. The rightmost normalized half-gap apex at depth d is congruent to y_(d+1) mod 2.

For L a power of two, let z(q) be the local transform on the reverse-coordinate block starting at q L, of length L. Lucas separation and inversion of the low-bit Pascal matrix give, for 0≤j<L,
```
z(q)_j = XOR over h⊆q of y_(h L + j).
```
If Q is a power of two, the low bits of q and q+Q below Q coincide, so **every term with h<Q cancels** from z(q)+z(q+Q). Thus a bit j in this difference forces an odd integer reading at depth ≥Q L−1 in the lane d+1≡j mod L. Different lanes give different readings. Compare a common marked block with several such displacements at once. The bitwise **union** of differences for Q≥Q_0 lower-bounds the number of odd readings at depth ≥Q_0 L−1. Adding their weights would be invalid: several disparities can use the same deep reading.

A chronological frozen word of length (Q_max+2)L−1 suffices: in that word the L starts j=0,...,L−1 of the earlier chronological block cover every future alignment exactly once, and there is room for every later comparison block. All compared length-L windows reverse locally, so for lag Δ=Q L their difference is just the local transform of the reversed L-window cut from g_i=x_i⊕x_(i+Δ). Taking the minimum over just these L alignments gives a permanent certificate for *every* future endpoint containing the frozen word.

For a single comparison the depth count is optimal as an inference from the two complete local vectors alone, when the rest of the word is unrestricted. Indeed in a given lane write a,b for the two observed bits. If they agree, either no global coefficient or the h=0 coefficient realizes them at no deep cost. If they differ, some h≥Q distinguishes the two blocks (take a one-bit h at bit Q, which toggles when q adds Q). Its column gives (0,1) or (1,0), and adding the h=0 column if needed gives the other pattern. Thus exactly one deep coefficient is needed in that lane. This optimality does not assume the unobserved coefficients can be filled by real primes.

## Exact replay on the first 327,679 odd primes

Take L=32,768 and lags Q=1,2,4,8. The frozen word ends at prime 4,680,503. Each union minimum below uses exactly the 32,768 possible common alignments. The single-lag result already holds once its shorter prefix in the last column is present. All depth guarantees apply simultaneously beyond 4,680,503.

| Minimum depth | Odd entries forced by union of all listed lags at least Q | Using just lag Q | Last prime for single lag |
| ---: | ---: | ---: | ---: |
| 32,767 | 30,541 | 16,013 | 1,275,737 |
| 65,535 | 28,432 | 16,007 | 1,742,537 |
| 131,071 | 24,242 | 16,038 | 2,699,453 |
| 262,143 | 15,992 | 15,992 | 4,680,503 |

Here is an independent straightforward replay in JavaScript. The packed sliding formula replaces a reversed window with its new first bit followed by the old window truncated at its end. If y is the old transform and y' is the new one, y'_0 is the new bit and y'_(i+1)=y'_i XOR y_i. Equivalently take prefix XOR of the left-shifted transform with the new low bit. Direct butterflies check eight alignments per lag; independent 32-bit and BigInt single-lag computations also agree for Q=1,4,8.

```js
const L=32768, Q=[1,2,4,8], N=10*L-1, primes=[];
const composite=new Uint8Array(5000001);
for(let p=3;p<composite.length&&primes.length<N;p+=2) if(!composite[p]){
  primes.push(p);
  for(let j=p*p;j<composite.length;j+=2*p) composite[j]=1;
}
if(primes.length!==N || primes.at(-1)!==4680503) throw Error("sieve");
const x=primes.map(p=>(p>>1)&1), g=(i,q)=>x[i]^x[i+q*L];
function pc(x){
  x=x-((x>>>1)&0x55555555);
  x=(x&0x33333333)+((x>>>2)&0x33333333);
  return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;
}
function read(end,q){
  let b=Uint8Array.from({length:L},(_,i)=>g(end-i,q));
  for(let a=1;a<L;a*=2)for(let i=0;i<L;i++)if(i&a)b[i]^=b[i-a];
  let z=new Uint32Array(L>>>5);
  for(let i=0;i<L;i++)z[i>>>5]|=b[i]<<(i&31);
  return z;
}
let Z=Q.map(q=>read(L-1,q)), best=Q.map(()=>Infinity), single=best.slice();
for(let j=0;j<L;j++){
  if(j%4096===0)
    for(let k=0;k<4;k++)
      if(read(L-1+j,Q[k]).some((v,i)=>Z[k][i]!==v))throw Error("replay");
  let w=new Int32Array(4),v=new Int32Array(4);
  for(let r=0;r<Z[0].length;r++){
    let a=0;
    for(let k=3;k>=0;k--){
      let b=Z[k][r];a|=b;w[k]+=pc(a);v[k]+=pc(b);
    }
  }
  for(let k=0;k<4;k++){best[k]=Math.min(best[k],w[k]);single[k]=Math.min(single[k],v[k]);}
  if(j+1<L)for(let k=0;k<4;k++){
    let bit=g(L+j,Q[k]),carry=0,z=Z[k];
    for(let r=0;r<z.length;r++){
      let old=z[r],a=(old<<1)|bit;bit=old>>>31;
      a^=a<<1;a^=a<<2;a^=a<<4;a^=a<<8;a^=a<<16;
      a^=-carry;carry=a>>>31;z[r]=a;
    }
  }
}
if(best.join()!=="30541,28432,24242,15992" ||
   single.join()!=="16013,16007,16038,15992") throw Error("certificate");
```

## What this buys for integer folds

Let a_t denote the actual integer reading at right-edge depth t. To keep the reverse accepted set a full interval, the fold at t must satisfy a_t≤1+Σ_(u>t)a_u. One of the table rows therefore certifies this local inequality whenever t<its minimum depth and a_t is at most one plus its witness count. For example, beyond prime 4,680,503 every pivot strictly shallower than 262,143 with size at most 15,993 passes this test. This is a conditional *pivot bound*, not a claim of completeness of every full integer edge, since deeper or larger pivots still need checking. Fixed frozen words also do not give a growing radius to compare against the [Baker–Harman–Pintz prime-gap scale](https://doi.org/10.1112/plms/83.3.532). To obtain a growing version one needs an arithmetic lower bound for these transformed lag differences across all alignments, or independent integer control of the folds the finite budget cannot pay.
