# One endpoint suffices for 1,497 unrestricted terminal gaps

Start from [Littlewood's 2,008-gap binary cooling certificate](https://github.com/eliottcassidy2000/math/blob/2d03ca04d615da26662a43d2ba54e0a256335a1a/research/littlewood-gilbreath-height-layers-1409-terminal-gaps.md). The anchor is 80,420,113, with N=4,692,519 old normalized half-gaps. Append any positive synthetic half-gaps at most 8,192, with no parity restrictions. Every prefix of the 2,008-gap certificate inherits binary cooling at the old boundary (it is a prefix of each row of a longer extension), and hence its normalized apex is given by Pascal parity. The original prime-2 wall still needs zero parity reads; the present result is about the separate output of the normalized apex.

**Exactly 1,497 is the largest certified width for which one individual endpoint residue mod 4 suffices.** At that width, the answer is 1 exactly when the final odd endpoint is **3 mod 4**. No other gap magnitudes or residues are read. The only widths up to 2,008 with one-read normalized apex are 1, 9, 25, 89, 217, 473, and 1,497.

## Sharp budget curve

At width 1,497+q for 1≤q≤511, precisely **2^popcount(q)** individual endpoint residues are necessary and sufficient, even with adaptive clean reads. This gives the full optimal width curve up to the presently cited bound:

| endpoint reads available | maximum certified width |
|---:|---:|
| 1 | 1497 |
| 2 | 1753 |
| 4 | 1881 |
| 8 | 1945 |
| 16 | 1977 |
| 32 | 1993 |
| 64 | 2001 |
| 128 | 2005 |
| 256 | 2007 |
| 512 | 2008 |

For a budget strictly between table entries the maximum is the earlier width. Thus one further append need not cost one more read: at the far endpoint, adding one append from width 2,007 to 2,008 doubles the exact budget. The cooling and original-wall certificates are unaffected by this different read cost.

## Proof from the marked Lucas boundary

At width k, put d=N+k−1. The selected normalized input positions are the indices s that are binary submasks of d; the first appended index is N. Write e_i for the parity of the sum of the first i appended half-gaps. It is a known affine function of endpoint i modulo four, and e_0 is known. Gap i has parity e_i+e_(i−1) modulo two. For a run of consecutive selected appended positions, its sum therefore telescopes to its two endpoint bits, except that a run starting with the first append uses the known anchor at its left. All remaining endpoint bits are independent under the synthetic model: map any proposed endpoint sequence to chosen gaps 1 or 2 by successive XOR. Hence if an endpoint bit occurs in the final linear form, omitting it always leaves two indistinguishable inputs of opposite output, even for adaptive queries. These are individual endpoint queries, not parity pools.

Let b be the number of trailing ones of d. The last 2^b positions form a selected run and the preceding position, if any, is not selected. Thus one endpoint suffices iff **k≤2^v₂(N+k)**. At k=1497 there is one block with 2,048 positions and the selected tail starts before N. The sieve replay below verifies all seven widths and the anchor offset.

More strongly let D=N+1497=4,694,016=2,292·2,048. For k=1497+q with 1≤q≤511, d=D+q−1. The old part of the appended region before D lies in the preceding 2,048-block, whose high index 2,291 has its low bit one; d has high index 2,292 with that bit zero. Thus no pre-D appended positions enter. In the last block, the chosen positions are exactly the binary submasks of q−1. If t=v₂(q), these form 2^(popcount(q−1)−t) disjoint runs of length 2^t, none touching the known anchor. Each run costs two reads. Since popcount(q−1)=popcount(q)−1+t, the exact cost is 2^popcount(q). For j≥1 the largest nine-bit q with at most j ones is 512−2^(9−j); add it to 1497 for the table.

## Offset and finite verification

```js
const X=80420113,N=4692519,expected=[1,9,25,89,217,473,1497];
const W=Array.from({length:2008},(_,i)=>i+1).filter(k=>k<=((N+k)&-(N+k)));
if(W.join()!==expected.join())throw Error("one-read widths");
const P=new Uint8Array((X>>1)+1);P[0]=1;
for(let p=3;p*p<=X;p+=2)if(!P[p>>1])for(let n=p*p;n<=X;n+=2*p)P[n>>1]=1;
let n=0,last=3,offset=W.map(()=>0);
for(let p=5;p<=X;p+=2)if(!P[p>>1]){
 if(((p-last)/2)&1)for(let j=0;j<W.length;j++){
  const d=N+W[j]-1;if((n&d)===n)offset[j]^=1;
 }
 n++;last=p;
}
if(n!==N||last!==X||offset.join()!=="0,1,1,1,1,1,0")throw Error("anchor offset");
for(let k=1498;k<=2008;k++){
 const d=N+k-1,selected=i=>i>0&&i<=k&&((N+i-1)&d)===N+i-1;
 let cost=0,b=0,q=k-1497;
 for(let j=1;j<=k;j++)if(selected(j)!==selected(j+1))cost++;
 for(;q;q&=q-1)b++;
 if(cost!==2**b)throw Error("endpoint cost");
}
```

This exact optimality is for the coarse endpoint-query model on the stated bounded synthetic extensions, not for consecutive-prime extensions or an infinite Gilbreath wall.
