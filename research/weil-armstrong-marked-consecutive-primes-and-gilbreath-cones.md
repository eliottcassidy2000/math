# Two-digit Armstrong marks in the actual consecutive-prime triangle

Mark every prime with a two-digit Armstrong representation in any radix. The [all-radix sparsity bound](https://github.com/eliottcassidy2000/math/blob/d2326984fdc560650108b8493db43d8254f682a2/research/narcissistic-value-ordered-two-digit-sieve.md) says there are O(√X) marks through X. This note keeps **actual prime ranks**, in contrast to twin-slot counts or tests over residue candidates.

A half-gap cell at depth d, indexed from zero at the base, uses d+2 consecutive primes. At most (d+2)O(√X) depth-d cells through X have a marked prime anywhere among these inputs: each marked prime lies in at most d+2 such intervals. Thus if d=o(√X/log X), the affected share of depth-d cells is o(1), by the prime number theorem. This is locality of the original triangle with marked addresses held fixed. It does not justify deleting primes and compacting the index, moving their neighbors, or concluding that the far-left wall avoids a sparse exceptional set.

Every marked prime is odd and 1 mod 4, so consecutive marked primes yield even base half-gaps. A cluster of k such primes creates k−1 even half-gaps, and each contained iterated difference is even. The converse need not hold: unmarked primes of the same residue also create even runs.

## Exact scan

Through X=10^6 there are 1,235 marked primes, in 1,165 singleton blocks and 35 pairs. Through X=10^8 there are 12,562 marked primes, in 12,300 singleton blocks, 128 pairs and **two triples**, with no longer block. The triples are (2464897,2464901,2464909) and (81180149,81180181,81180221). The first gives half-gaps (2,4) and first difference 2, the second half-gaps (16,20) and difference 4. Neither is a claim about the longest actual even run without requiring the marks. In the 10^8 scan, the immediately preceding and following half-gaps of the marked primes are odd 6,951 and 7,102 times, respectively.

```js
function scan(X){
 const S=new Uint8Array((X+1)>>1);
 for(let p=3;p*p<=X;p+=2)if(!S[p>>1])
   for(let j=p*p;j<=X;j+=2*p)S[j>>1]=1;
 const mark=new Set;
 for(let a=1;a*a+(a+1)**2<=X;a++)for(let t=1;;t++){
   const n=a*a+(a*t+1)**2;
   if(n>X)break;
   if(n%2&&!S[n>>1])mark.add(n);
 }
 let last=3,cur=[],counts={},triples=[],odd=[0,0];
 const close=()=>{if(cur.length){
   counts[cur.length]=(counts[cur.length]??0)+1;
   if(cur.length>=3)triples.push(cur);
   cur=[];
 }};
 for(let p=3;p<=X;p+=2)if(!S[p>>1]){
   const parity=((p-last)>>1)&1;
   if(mark.has(p)){odd[0]+=parity;cur.push(p);}else close();
   if(mark.has(last))odd[1]+=parity;
   last=p;
 }
 close();
 return {total:mark.size,last,counts,triples,odd};
}
console.log(scan(1e6),scan(1e8));
```

The chart a²+(at+1)² is exhaustive for marked primes since a prime norm has gcd(a,c)=1; the two-digit carry then forces c≡1 mod a. Adding and testing n with a,t positive gives exactly the marked prime values, deduplicated by the set. This tests contact with genuine prime parities and sparse height origins, not independence or a proof of Gilbreath. The [primitive/composite inert-erasure count](https://github.com/eliottcassidy2000/math/blob/37c1239dfd9689979ad3f87cfb81ea69800b079b/research/weil-armstrong-all-inert-primes-erased-weighted-simplex.md) counts a different marked carrier and cannot replace this scan.
