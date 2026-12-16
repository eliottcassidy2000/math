# The local adaptive two-prime Pell payload needs exactly 43 bits

This closes the [43-or-44-bit gap](https://github.com/eliottcassidy2000/math/blob/d2f1f1b67e0b3097848721d4a64ff40d242a2be7/research/collatz-pell-two-prime-one-wrong-bit-local-vs-pooled.md). The two independent address alphabets have 3,281,302 and 37,643 elements; all pairs occur in the marked Collatz Pell family. Every query is a binary predicate of exactly one local address, and at most one reply can be flipped. **43 adaptive bits are necessary and sufficient**, matching the pooled fixed encoder and improving on the 47-bit fixed local cost. No reader has to see the other's address.

## Put the clean addresses in low-degree cube subsets

Pick 3,281,302 words from a subset of the 22-cube whose induced maximum degree is 18, and 37,643 words from a subset of the 16-cube of induced maximum degree 8. Here degree counts the other *valid* labels one bit away. The explicit subsets are inverse images under binary syndrome maps, i.e. XOR the selected coordinate columns. Restricting to the required number of words can only lower the degree.

* Large alphabet: use four copies of column 3, then two copies of each of 4,5,6,8,9,10,12,13,14 in four-bit syndromes. Exclude only the three syndromes 0,1,2. At syndrome 3 the first four columns all exit. In any other two-dimensional coset, the six matching columns map to three distinct positions of the plane {0,1,2,3}, twice each, so at least four exit. This leaves 13·2^18=3,407,872 words and degree at most 22−4=18.
* Small alphabet: use five-bit columns `16,6,4,24,14,12,28,8,21,30,24,12,15,10,14,18` and keep syndromes `0,2,5,8,9,11,12,13,14,15,17,19,20,22,24,25,26,27,31`. The replay verifies rank five and checks, for each of the 19 retained syndromes, that at most eight columns stay inside. This leaves 19·2^11=38,912 words and degree at most eight.

## Five questions after the 38 index bits

First ask all 38 index bits. If one received index is invalid, the lie is already spent and the other index is correct. At most 22 one-bit neighbors of the invalid index are possible, so at most five truthful questions to that reader finish.

Otherwise the candidates are the reported pair itself, at most 18 alternatives changing only the large index, and at most eight changing only the small one. Every noncentral candidate has already spent its lie. Partition the named alternatives into groups of sizes at most **15 large, 7 small, 3 large, 1 small**, in that order. For each group ask its own reader whether its index is in that group.

* A zero rules out the group and leaves the central pair possible.
* A one at the j-th group leaves only that group and the central pair, with the lie spent in every case. The other index is fixed. Including the central pair gives at most 16, 8, 4, or 2 candidates, respectively. Thus at most 4, 3, 2, or 1 more truthful local bits finish, for a total of at most five beyond the index bits.

If all four answers are zero, the central pair wins. The clean index stage does not assume a priori which side might suffer the flip. The degree cut, rather than an extra parity reply, gives a follow-up schedule that works on both sides.

For the lower bound, pad an adaptive tree to depth 42. Every secret pair produces 43 distinct transcripts, one with no flip and one for a first flip at each possible position. Different pairs' transcript sets must be disjoint. But 43·3,281,302·37,643 > 2^42, even without the locality restriction.

## Verification of the two cube subsets
```js
const A=[3,3,3,3,...[4,5,6,8,9,10,12,13,14].flatMap(x=>[x,x])];
const B=[16,6,4,24,14,12,28,8,21,30,24,12,15,10,14,18];
const T=[0,2,5,8,9,11,12,13,14,15,17,19,20,22,24,25,26,27,31];
function check(cols,r,keep,cap,need){
 const span=new Set([0]);
 for(const c of cols)for(const a of [...span])span.add(a^c);
 if(span.size!==2**r||keep.length*2**(cols.length-r)<need)throw Error("rank or size");
 const K=new Set(keep);
 if(K.size!==keep.length)throw Error("duplicate");
 for(const a of K)if(cols.filter(c=>K.has(a^c)).length>cap)throw Error("degree");
}
check(A,4,Array.from({length:13},(_,i)=>i+3),18,3281302);
check(B,5,T,8,37643);
if(43n*3281302n*37643n<=2n**42n)throw Error("packing");
```
