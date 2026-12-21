# All optimal three-punctures of the attained row-155 ceiling bank

Use the [literal 4,256-cut bank at uniform distance 2,240](https://github.com/eliottcassidy2000/abstract-structures/blob/6547c6744d9d82f5150cbc3f8ef216d1674f8d92/concepts/marked-path-jet-comparison/gilbreath-row155-exact-2240-simple-uniform-bank.md). There are exactly **768,798** ways to delete three reads and retain distance 2,238. Every read lies in at least 473 and at most 595 such triples. Every triple may be extended by any fourth deleted read, giving **3,269,697,894** distinct optimal four-punctures at distance 2,237 that contain a good triple. There are also four-punctures not of this form. The [distance optima](https://github.com/eliottcassidy2000/abstract-structures/blob/676dd2a5f5b5b7594a5824c53aaa88937bd0b1a5/concepts/marked-path-jet-comparison/gilbreath-row155-six-exact-budgets-around-2240.md) were known; this classifies and counts their punctures in the specified bank.

## Exact named triple test

For k deleted balanced masks, let w(s) count the words whose corresponding sign pattern is s∈{−1,1}^k, and G(s)=w(s)−w(−s). No pair loses all k disagreements precisely when the support of w contains no antipodal pair, equivalently w=max(G,0) pointwise. The odd Walsh support of G has no singleton coefficient because every column is balanced.

For k=3 only the triple character remains, so the antipode-free support is exactly one parity class with equal multiplicities. Word zero has all positive signs, hence the three normalized masks XOR to zero on every word and therefore as coordinate masks. Conversely a zero-XOR triple has no complementary patterns. One cannot have two different zero-XOR triples inside a four-set of distinct masks, since canceling their two common masks would make the other two equal. That proves the exact counting multiplier for triple-containing four-punctures. For three or four deletions, retaining the stated target distance is exactly the antipode-free condition.

## Four-cut extension: a short catalogue of possible pattern types

For k=4 the only odd characters left are the four triple characters. Write G(s)=(product s_i)(Σ b_i s_i)/2. Indeed b_i is one-fourth of the unnormalized triple Walsh coefficient omitting i: Fourier inversion gives G(s)=(product s_i)(Σ β_i s_i)/8. Since G is integral, flipping one sign forces β_i divisible by four, and the sum of the b_i is even. Each |b_i|≤5. Up to relabeling and complementing columns, sort the absolute b_i. The mass equation is Σ_s |Σ_i b_i s_i|=80. Its solutions are
```
(0,0,1,5) (0,0,3,5) (0,0,5,5) (0,1,2,5) (0,1,4,5)
(0,2,3,5) (0,2,4,4) (0,3,3,4) (1,1,1,5) (1,1,3,5)
(1,2,2,5) (2,2,4,4) (2,3,3,4)
```
The (0,0,5,5) pattern forces two identical columns up to complement: two triple characters are constant, so their product fixes a pair of bits. It is excluded for distinct normalized reads. This is a universal catalogue for balanced four-column antipode-free patterns on 20 labels; it does not assert that each type is realized by the physically available masks. The actual masks **9999,12070,5907,14389** realize type (1,2,2,5) in the ceiling bank. They have no XOR-zero triple, since none of the four triple coefficient magnitudes is 20.

## Replay from the pinned literal mask bank

```js
// Set hex to the pinned ceiling bank's literal mask block.
const M=hex.replace(/\s/g,"").match(/.{4}/g).map(x=>parseInt(x,16));
const S=new Set(M), F=new Map(M.map(m=>[m,0]));
let n=0;
for(let i=0;i<M.length;i++)for(let j=i+1;j<M.length;j++){
 const a=M[i],b=M[j],c=a^b;if(c<=b||!S.has(c))continue;
 n++;for(const m of [a,b,c])F.set(m,F.get(m)+1);
}
if(n!==768798||Math.min(...F.values())!==473||Math.max(...F.values())!==595||
   n*(M.length-3)!==3269697894)throw Error("census");
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const E=[9999,12070,5907,14389];
function bit(x){let s=0;for(;x;x&=x-1)s^=1;return s;}
const A=C.map(x=>E.reduce((s,m,j)=>s|(bit(x&m)<<j),0)),T=new Set(A);
if(E.some(m=>!S.has(m))||A.some(s=>T.has(15^s)))throw Error("four-puncture");
if(E.map((_,i)=>Math.abs(A.reduce((s,x)=>s+1-2*bit(x&(15^(1<<i))),0)/4)).sort((a,b)=>a-b).join()!=="1,2,2,5")throw Error("Walsh type");
```
This is a finite readout classification, not a new infinite prime-wall bound.
