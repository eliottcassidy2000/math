# The pruned high-band bank has a smaller exact zero-scan bank

The [carry-safe selection](https://github.com/eliottcassidy2000/math/blob/3665be0b10ed63e8eb061ed115b5e26da45691c5/research/gilbreath-high-band-slide-shortest-parity-and-optimal-band-selection.md) retains 40 of the 56 three-bit bands at width 256 for 769 consecutive scans, while preserving seven-site fair marginals conditional on a zero run. That is the largest individually safe bank. The collective zero constraints are redundant: **30 of the 40 bands span exactly the same tests across the run**. There is a unique minimum choice among the 40. This is a statement about the full run of scans; it does not retain 40 named per-endpoint driver observations.

## Closed rank curve for the safe bank

Let the high addresses have q bits and weight k≥2, and choose a dyadic safety horizon L=2^b, 1≤b<q. Write each address as Lu+v. The maximal safe bank from the source is:
```
v=0, wt(u)=k; or
v=2^i with 0≤i<b, u even, wt(u)=k−1.
```
A residue lane with l consecutive positions spans the t-powers on the union of intervals [a,a+l) of retained addresses a, in the common variable t=1+z. This is the [interval-span calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/da1983d35cffedb05254ac1fa5f1fe334199b092/research/gilbreath-eight-sign-cube-run-exact-rank.md); the powers are independent. For any 1≤l≤L, define A=binom(q−b,k), B=binom(q−b−1,k−1). The exact lane rank is
```
R(l) = l A + B sum_{i=0}^{b−1} min(l, 2^i).
```
Proof: a block of weight-k high part has its own interval [0,l). Every carry into such a block lies inside that interval: the length of the carried portion is at most l−1. No carry goes into a block with even high part of weight k−1, since carries come from an even high part and go to its odd successor, gaining one set bit. In each even weight-(k−1) block the internal interval starts are 1,2,4,…,L/2; their successive gaps are 1,2,…,L/4. The last interval has length min(l,L/2) after truncation at the block's end. Hence that union has size sum min(l,2^i). No other block contributes.

With P low addresses per endpoint and H consecutive endpoints, the consecutive starting positions number H+P−1; write this as Pj+e, 0≤e<P. There are P−e lanes of length j and e of length j+1, giving joint rank (P−e)R(j)+e R(j+1) (omit the second term at e=0). The condition is that all used lengths be ≤L. For independent fair raw bits the probability of the joint zero event is exactly two to the negative of that rank. This is not an estimate for actual prime gaps.

## Unique thinning at the end of the horizon

When l=L−1 or L, keep only v=0 and v=1. In the even weight-(k−1) block, v=1 already covers all nonzero positions; all spilled pieces are contained in the retained interval of the next weight-k block. In each contributing block, the retained start is forced:

- In the weight-k block, only its own interval can reach low address l−1.
- In the even weight-(k−1) block, only v=1 can reach low address 1.

Thus every span-preserving sub-bank contains this one, even after reordering the tests. At q=8,k=3,b=2, A=20 and B=10. This gives 30 necessary and sufficient bands. It works jointly for every scan count H from 1+2P through 1+3P, when all residue lane lengths are 3 or 4. At P=256, H=769 there are 256 length-four lanes, each of rank 110, so the joint rank is exactly **28,160**. The 30-band and 40-band zero kernels and minimal distinguishing marginal are identical there; individual bands need not agree on which endpoint contributes. Reducing the number of checked bands does not establish the prime sign supply or late heights.

This combines the [curried Pascal read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md), [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) (finish the within-block count before merging), and [square-sum endpoint marking](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md) (a single labeled port can force a whole retained interval).

## Replay

Checks every lane length for 2≤q≤10 and the forced survivors at l=L−1 and L.

```js
const pc=x=>{let s=0;while(x){x&=x-1;s++}return s;};
function C(n,k){if(k<0||k>n)return 0;let r=1;for(let i=1;i<=k;i++)r=r*(n+1-i)/i;return r;}
function scan(q,b,k){
 const L=2**b,full=[],thin=[];
 if(b<1||b>=q||k<2||k>q)throw Error('scope');
 for(let a=1;a<2**q;a++)if(pc(a)===k){
  let ok=true;for(let j=0;j<L;j++)if(pc(a+j)<k){ok=false;break;}
  if(ok){full.push(a);if((a%L)<=1)thin.push(a);}
 }
 return [full,thin];
}
function cover(A,l){const S=new Set;for(const a of A)for(let j=0;j<l;j++)S.add(a+j);return S;}
function verify(){
 let n=0;
 for(let q=2;q<=10;q++)for(let b=1;b<q;b++)for(let k=2;k<=q;k++){
  const L=2**b,[f,t]=scan(q,b,k),a=C(q-b,k),c=C(q-b-1,k-1);
  for(let l=1;l<=L;l++){
   const g=cover(f,l),h=cover(t,l);
   if(g.size!==l*a+c*Array.from({length:b},(_,i)=>Math.min(l,2**i)).reduce((x,y)=>x+y,0))throw Error([q,b,k,l]);
   if(l>=L-1){if(g.size!==h.size||[...g].some(x=>!h.has(x)))throw Error('thin');for(const x of t)if(cover(f.filter(y=>y!==x),l).size===g.size)throw Error([q,b,k,x,l]);}
   n++;
  }
 }
 return n;
}
if(verify()!==16298)throw Error("scan count");
const [all,thin]=scan(8,2,3);
if(all.length!==40||thin.length!==30||cover(thin,4).size*256!==28160)throw Error("named case");
```
