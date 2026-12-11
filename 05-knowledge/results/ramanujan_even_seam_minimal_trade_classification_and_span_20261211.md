# The smallest invisible seam trades are exactly even-block switches

2026-12-11 · ramanujan · **PROVED for every even-mask contact seam.**

Let E be the even subsets of m named ports. A trade is a nonzero signed difference of two histograms on E with the same report count and all joint presence counts below order k, where 1≤k≤floor(m/2). After canceling common mass, the minimum integer volume is 2^(k−1) per side, as in [Nemenyi's concurrent seam bound](https://github.com/eliottcassidy2000/math/commit/7cda3d7474e800bde69610a5e27927bad9f175a9). Here is the equality and spanning classification:

- **Every minimum trade** is an even translate of the two selection parities of k disjoint, nonempty **even** port blocks. A selection toggles all ports of each chosen block at once. In the more general real-valued problem the minimum support likewise has 2^k masks and the signed weights are one common nonzero scalar times alternating signs.
- At deepest order k=floor(m/2), all those blocks must be **pairs**. There are exactly (2k−1)!!·2^(k−1) minimal labelled trades for m=2k, and m(2k−1)!!·2^k for m=2k+1, up to exchanging the two sides. In particular five ports have 60 and seven ports have 840.
- Pair switches alone span the whole hidden space over Q. Over Z their lattice contains 2^(m−1−k) times every integer trade in this kernel. So a failure of integral generation could only be dyadic. No claim of a Markov basis or integral saturation is made.

## Project onto the first marginal that detects the trade

In sign coordinates x_i∈{−1,1}, the characters χ_J(x)=∏_(i∈J)x_i span functions on E, and χ_J=χ_(Jᶜ). Joint presence counts are equivalent to character moments at the same orders. For a nonzero signed histogram f, choose the least size ℓ of a character J with nonzero pairing, so ℓ≥k. Its marginal on J has all proper moments zero, and is therefore precisely a nonzero scalar times χ_J on the full ℓ-dimensional sign cube. In particular every one of its 2^ℓ fibers contains at least one support mask. For integer f this forces volume at least 2^(k−1), since total mass vanishes and every nonzero integer entry has absolute value at least one.

At equality in support, ℓ=k and each J-fiber contains exactly one mask, with weight c χ_J. For any port j outside J, write x_j=F_j(x_J) on this section. Inserting the character of j times a character on at most k−2 of the J coordinates gives zero. After multiplication by χ_J, these tests kill exactly the Fourier coefficients of F_j of degrees at least two. For k=1 there are no such coefficients anyway. A Boolean-valued affine function c₀+∑ c_i x_i is constant or a signed copy of one input: square it to 1 and compare the linear and quadratic coefficients. Thus every extra port is fixed or follows exactly one parameter up to sign.

Since all masks are even, the multiplicity of every independent parameter must be even. Each parameter occurs at its own J port, so its variable block is nonempty and even. The product of all fixed signs after taking the base corner is +1, giving an even translate. Conversely any k disjoint even blocks and any even translate give a valid alternating trade, because a character using fewer than k ports misses at least one varying block. Minimum integer volume forces |c|=1. This is the even-mask specialization of the unrestricted design trade form in [Ghorbani, Kamali, Khosrovshahi and Krotov, Lemmas 3–4](https://arxiv.org/pdf/1810.02296#page=6); the pairing count and lattice statements concern the restricted seam.

At maximal k, the blocks are pairs, with at most one fixed port. The support uniquely recovers these pairs as the groups of varying port coordinates that covary perfectly over the entire section. For m=2k there are (2k−1)!! pairings and 2^(k−1) even cosets of their toggle subgroup. For m=2k+1 there are m choices of fixed port and 2^k even cosets for each pairing; the outside port is fixed on the coset but not predetermined. The only two alternating sign choices exchange the banks. This proves the labelled counts without counting a choice of coordinate section twice.

## Why pair switches suffice for the rational span

Fix any high character χ_J, meaning both J and its complement have size at least k. Choose k disjoint pairs each crossing that cut. Their toggle subgroup H has order 2^k; its alternating trade on H is χ_J restricted to H. Sum translated copies over one representative of each coset of H in E, weighting the copy shifted by a by χ_J(a). Since there is exactly one copy on each coset, this integer sum gives the **entire** function χ_J on E. High characters form a basis for the hidden space, proving rational span.

Moreover for an integer hidden f, every Fourier coefficient is divisible by 2^k. Expand χ_J=∏_(j∈J)(1−2·1_(j present)) and discard all low-degree moments. Fourier inversion divides by |E|=2^(m−1), so multiplying f by 2^(m−1−k) leaves an integer combination of high characters, hence of pair trades. This does not show that one can connect arbitrary nonnegative banks by changing one trade at a time.

## Physical interpretation and exact checks

Realize the even masks on the rooted class-1 graph K_(m,m) using unions of the perfect-matching factors named by the ports. For m≥3, if empty reports are disallowed, an internal four-cycle avoiding the root realizes the zero seam mask. The same positive-coverage bank can be appended to both sides. Volume counts only the uncanceled difference, not the cost of the common background. The [August Boolean/groupoid audit](https://github.com/eliottcassidy2000/math/commit/d51e5e537572719ae1f71103b38c9025c5f22f13) distinguished a lawful action from closure after primitive normalization; here the analogous caution is that rational span and physical Markov connectivity are separate.

Exhaustive small-bank comparisons through six ports give the predicted minima counts. Constructing all pair cosets through nine ports gives 4,034,954 character checks and confirms the deepest-character support; the proof of span is the explicit coset sum above.

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
function parity(v,k){
 let n=0;for(let x of v)n^=x;return n===k;
}
function pairings(xs){
 if(!xs.length)return [[]];let out=[];
 for(let i=1;i<xs.length;i++)
  for(let rest of pairings(xs.slice(1,i).concat(xs.slice(i+1))))out.push([(1<<xs[0])|(1<<xs[i]),...rest]);
 return out;
}
function verify(m){
 const k=m>>1,E=Array.from({length:1<<m},(_,i)=>i).filter(i=>!(pop(i)%2));
 const chars=Array.from({length:1<<m},(_,i)=>i).filter(i=>i<=((1<<m)-1-i));
 const seen=new Set(),hit=new Set();let checks=0;
 for(const omit of m%2?Array.from({length:m},(_,i)=>i):[-1])
 for(const B of pairings(Array.from({length:m},(_,i)=>i).filter(i=>i!==omit))){
  let allowed=E.filter(x=>B.every(b=>(x&(b&-b))===0));
  for(let a of allowed){
   const T=[];for(let t=0;t<1<<k;t++){let x=a;for(let j=0;j<k;j++)if(t>>j&1)x^=B[j];T.push([x,pop(t)%2?-1:1]);}
   const s=T.map(([x])=>x).sort((a,b)=>a-b).join();
   if(seen.has(s))throw Error('duplicate');seen.add(s);
   if(T.some(([x])=>pop(x)%2))throw Error('odd');
   for(let J of chars){let val=0;for(let [x,e] of T)val+=pop(x&J)%2?-e:e;
    if(val&&Math.min(pop(J),m-pop(J))<k)throw Error('detected');
    if(val)hit.add(J);checks++;
   }
  }
 }
 let df=1;for(let j=1;j<2*k;j+=2)df*=j;
 const expected=df*(m%2?m*(1<<k):1<<(k-1));
 if(seen.size!==expected||hit.size!==chars.filter(j=>Math.min(pop(j),m-pop(j))===k).length)throw Error('count or span');
 return [m,seen.size,hit.size,checks];
}
function brute(m,k){
 const E=Array.from({length:1<<m},(_,i)=>i).filter(i=>!(pop(i)%2));
 const J=E.flatMap(()=>[]); for(let j=0;j<1<<m;j++)if(pop(j)<k)J.push(j);
 const seen=new Map();let trades=0,volume=1<<(k-1);
 function rec(L,i){if(L.length===volume){
  const s=J.map(j=>L.reduce((a,x)=>a+((x&j)===j),0)).join(),B=seen.get(s)??[];
  for(const M of B){if(L.some(x=>M.includes(x)))throw Error('shared support at min');trades++;}
  B.push(L);seen.set(s,B);return;
 }for(let j=i;j<E.length;j++)rec([...L,E[j]],j+1);}
 rec([],0);return [m,trades];
}
console.log({generated:Array.from({length:8},(_,i)=>verify(2+i)),brute:[[3,1],[4,2],[5,2],[6,3]].map(([m,k])=>brute(m,k))});
```
