# Omitted syndromes: span, not count, decides the one-copy penalty

**Proved.** Let V be binary dimension n and let E be a known set of excluded nonzero syndromes. The input is zero or a nonzero vector outside E. Distinguish these with one adversarial wrong report, querying nonzero linear forms adaptively. Each form has either one or two physical copies, as specified. Suppose that at least one rival is allowed. Put d=max dim K over subspaces K with K\{0} contained in E, and r=n-d.

* Every strategy needs at least **r+2** reports, even with unbounded copies.
* For d>=1 and r>=2 the two-copy budget equals **r+2**.
* If d=1 and n>=3, the one-copy budget is **n+1 when E spans V**, and **n+2 otherwise**.
* If E is exactly K\{0} for a nonzero subspace K of codimension r>=2, the one-copy budget equals **r+3**.

For example, {1,2,4,8} and {1,2,4,7} omit the same number of vectors in binary dimension four and contain no full punctured plane. They need respectively five and six distinct forms. The three omissions {1,2,3} remove a plane, lowering the budgets to four with copies and five without. Numbers in these examples encode binary coordinate masks.

Sources: [Petersen face-pool atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/f9047cf115b2de83dbcdd5abe417ce9707a18dd1/abstract-concepts/petersen-hemi-dodecahedron-seven-face-pools.md), [one omitted vector](https://github.com/eliottcassidy2000/math/blob/aa23452a154b30a982eed5c5bbe146d1798fc99e/research/one-lie-face-pools-forbidden-vector-adaptive-dimension-law.md), and [independent fixed and adaptive results](https://github.com/eliottcassidy2000/math/blob/eb3fd0484fe6e3f6a8c18813359ddaf9a99408b2/research/ramanujan-one-hole-binary-face-pool-sharp-feedback-and-fixed.md). The new invariant is the span of *omitted inputs*, not the rank of a fixed report bank.

## Shared lower bound and quotient strategy

With one query left on an all-zero path no rival can still explain that path with at most one lie: zero can mimic either final answer. Thus the preceding linear map must send each allowed rival to weight at least two. Its kernel has dimension at most d. If there are only r preceding forms, rank must be exactly r, the kernel has dimension d, and every unit word is in the image. A complete preimage of one unit word cannot be excluded: it would combine with the punctured kernel to exclude a subspace of dimension d+1. This proves r+2. In case a strategy would stop early after zeros, apply the same necessary test after padding that transcript with arbitrary forms; any earlier valid stopping point would still have no compatible rival.

For r>=2, use r distinct quotient coordinate forms and their sum. The true word is even and zero precisely for zero among the allowed inputs. All-zero reports settle zero and at least two ones settle nonzero. On a one-hot report every surviving input has used the lie, and the form with the positive report is the only repair needed. Its second copy gives r+2 total. With one copy and d>=1, instead use two fresh forms g and g+f where g is nonzero on K and f is the indicated quotient form. Their XOR is the desired repair, at cost r+3 total.

## The exact non-plane case d=1

Suppose a one-copy tree works in n+1. Its first n forms on the all-zero path give a map A of rank n or n−1. Rank n means the n unit preimages must be excluded, so E spans V. In rank n−1, the kernel is {0,w} with w excluded. No nonzero coset of the kernel is entirely excluded, since otherwise the three nonzero elements of a plane are excluded. Thus the image contains no unit and is the even hyperplane.

Change only the nth report to one. Every pair of preimages of e_i+e_n contains at least one allowed rival, and those surviving rivals and zero have used the lie. To resolve, the last form must be one on every surviving rival. If it annihilates w, it is forced to agree with the nth form on the basis e_i+e_n, a forbidden repeat. If it does not annihilate w, each pair must contain an excluded preimage on which the form is zero. These n−1 excluded vectors project to a basis modulo w, and w is excluded too. Again E spans V.

Conversely, if E spans V, query the n coordinate forms of an excluded basis. No allowed rival has a singleton truth word. On a one-hot report, all surviving rivals have two ones including that position and have spent the lie, as has zero. Query the sum of all other coordinate forms: it is one on every survivor other than zero and is a fresh form because n>=3. This gives n+1.

## Sharp subspace case

If E is the punctured K and an r+2 tree existed with one copy, the first r+1 forms would have rank r or r+1. At rank r+1, the restriction to K has rank one: its kernel is the total kernel of dimension d−1, contained in K. Thus its image cannot contain all r+1 units. At rank r, the kernel is K and the image is the even hyperplane, because a nonzero report cannot come from K. On the late one-hot branch all preimages of every e_i+e_(r+1) are allowed rivals. A resolving form must be one on each complete coset, hence annihilate K and equal the last opening form. The repeat is unavailable, proving r+3.

Small exact decision-tree controls:

```js
function budget(n,E,copies){
 const N=1<<n, full=(1<<N)-1;
 const root=full^E;
 const parity=x=>{let r=0;while(x){r^=x&1;x>>=1;}return r;};
 const Q=Array.from({length:N},(_,q)=>Array.from({length:N},(_,x)=>x)
   .reduce((m,x)=>m|(parity(q&x)<<x),0));
 const mem=new Map();
 function go(A,B,U,W,d){
  const Z=A|B;
  if(!(Z&1)||Z===1)return true;
  if(!d || (d===1 && ((A&1)||(A&~1))))return false;
  const key=[A,B,U,W,d].join();
  if(mem.has(key))return mem.get(key);
  for(let q=1;q<N;q++)if(!(W>>q&1)){
   const S=Q[q], R=full^S, V=U|(1<<q), T=copies===1?V:W|(U&(1<<q));
   if(go(A&R,(B&R)|(A&S),V,T,d-1)&&go(A&S,(B&S)|(A&R),V,T,d-1)){
     mem.set(key,true);return true;
   }
  }
  mem.set(key,false);return false;
 }
 for(let k=1;k<=8;k++)if(go(root,0,0,0,k))return k;
}
const mask=xs=>xs.reduce((m,x)=>m|(1<<x),0);
const cases=[
 [4,[1,2,4,8],5,5], [4,[1,2,4,7],5,6], [4,[1,2,3],4,5],
 [3,[1,2,4],4,4], [3,[1,2],4,5]
];
for(const [n,ex,two,one] of cases){
 const E=mask(ex);
 if(budget(n,E,2)!==two||budget(n,E,1)!==one)throw Error(ex);
}
```

This result is about selectable binary forms. It neither constructs face sets realizing arbitrary omissions nor changes the missing antipodal bit of the Petersen embedding.
