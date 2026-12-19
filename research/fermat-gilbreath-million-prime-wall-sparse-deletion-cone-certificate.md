# A million-scale anchored Gilbreath deletion cone certificate

2026-12-19. **Exact finite computation and a general sparse-deletion gluing lemma.** This answers the request to separate first crossing at the actual prime-2 wall from translated cones. It complements [Erdős's exact right-edge interval test](https://github.com/eliottcassidy2000/math/commit/d5519c289d5fcb6976f58e8c3e368b0574e7ff94), [Weil's two-omission hole](https://github.com/eliottcassidy2000/math/commit/bce9130229d7d8fb78661bf3f929e32016dfa599) and the [binary-tail batch guard](https://github.com/eliottcassidy2000/abstract-structures/commit/42775245446f16504d6c437736c22f51982e1e0c).

For the actual prime list from 2 through 999,983, deleting **any one interior prime except 5, 7, 11, 23** leaves the entire leading-one trace intact (retain 2, 3 and the last prime). There are 78,497 odd primes here and 78,495 interior odd-prime deletion locations. Furthermore:

**Delete any subset of the 78,495 locations whose consecutive original prime indices are at least 116 apart. The entire modified prime-2 wall stays 1 if and only if none of the four exceptional primes is deleted.** This permits 677 adversarially chosen sparse deletions; the lemma covers all such subsets simultaneously, not just 677 separate tests. The first four offending deletions give first hot half-gap depths 0,1,2,6, corresponding to first original wall depths 2,3,4,8.

This is not a proof of Gilbreath: the finite actual tape is known, and neither arbitrary-height binary cooling nor sparse-deletion robustness is asserted beyond the tested prefix. It proves that arithmetic forcing of consecutiveness alone is not a necessary feature of finite wall survival.

## 1. Local cone principle

Take half-gaps g_j=(p_(j+1)-p_j)/2 for p starting at 3. Let R_d be their absolute-difference row at depth d. Omitting interior odd prime p_(k+1) replaces g_k,g_(k+1) by a single sum, shortening the word by one. Write R'_d for the modified row. At depth d, every cell whose dependency interval avoids modified position k is unchanged, after the appropriate index shift:
- j+d<k: R'_d[j]=R_d[j];
- j>k: R'_d[j]=R_d[j+1].
Only j between max(0,k-d) and min(k,length(R'_d)-1) needs computing. To update that cone, use the unchanged old row just outside its left and right ends. This exact locality reduces each single-deletion check through depth D from O(ND) to O(D²), with the original rows computed once.

Suppose the ordinary row at depth D0 is binary. If the deleted cone is entirely binary at depth d>=D0, then the whole new row is binary and stays binary forever. At all earlier depths with j=0 outside the cone, the actual undisturbed wall is unchanged; when j=0 enters the cone, test its exact integer value, not only parity.

If every single deletion in a finite bank has cooled by depth D, and pairwise consecutive original deletion indices differ by at least D+2, then the modified gap positions differ by at least D+1. No dependency interval of width at most D+1 can contain two edited entries. Thus every row-d cell for d<=D either agrees with the actual tape or with the corresponding single-deletion cone. At depth D all are binary. The leftmost cells before D can see at most the first deletion, so a single-deletion hot excursion occurs exactly when that excursion precedes cooling. Apply this with D=114. The four exceptional positions are within 10 primes of the start; any sparse deletion set containing one of them must have that deletion first, so its hot cell survives. This is a genuine first-hit certificate.

Recall why binary half-gap wall suffices: after the prime row, the first entry is 1 and the remaining entries are twice the half-gap row; subsequent first entries satisfy w_(d+2)=|w_(d+1)-2R_d[0]|. Until first heat, binary R_d[0] is exactly equivalent to w_(d+2)=1.

## 2. Exact census

Ordinary odd-prime half-gap row becomes entirely binary at depth 94 (depths 91–93 still have maximum 3). Among all single deletions the first certified depth >=94 is distributed as follows:
```
depth : deletion locations
94    : 78442
96    : 21
97    : 4
98    : 4
99    : 1
100   : 12
101   : 1
102   : 4
104   : 1
105   : 2
106   : 1
114   : 2
```
No cone remains hot at depth 114. One sharp depth-114 witness deletes 370,261; direct full-row computation independently verifies depth 114. Every true leftmost-half-gap value through the first 114 depths is binary (direct prefix replay). The only modified left-half-gap first failures are ([omitted prime, depth, first certified global-binary depth]) `[5,0,94],[7,1,94],[11,2,94],[23,6,94]`.

As an independent multiple-edit check, delete odd-prime indices 4+116j (zero-based from prime 3) strictly before the last. This deletes 677 primes: 13,673,1493,2383,3331,...,998861. Of the original 78,497 odd primes, 77,820 remain. Literal recomputation of the entire modified triangular array reaches a binary row already at **depth 90**, and every earlier leftmost entry is binary. The universal sparse-edit theorem uses 114, not this favorable instance.

For the shorter range through 10,000, the ordinary binary depth is 34, single-deletion maximum 44 (delete 7283), with the same four early hot exceptions.

## 3. Replay

```js
function census(X,limit=256){
const sieve=new Uint8Array((X>>1)+1),P=[];for(let p=3;p*p<=X;p+=2)if(!sieve[p>>1])for(let j=p*p;j<=X;j+=2*p)sieve[j>>1]=1;for(let p=3;p<=X;p+=2)if(!sieve[p>>1])P.push(p);
const g=Uint16Array.from(P.slice(1),(p,i)=>(p-P[i])/2),R=[g];let D=-1,maxs=[];
for(let d=0;d<=limit;d++){let a=R[d],M=0;for(let x of a)M=Math.max(M,x);maxs.push(M);if(a[0]>1)throw Error('original left half-gap wall');if(M<=1&&D<0)D=d;if(d===limit)break;const b=new Uint16Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i+1]-a[i]);R.push(b);}
if(D<0)throw Error("ordinary rail not cooled");let hist={},bad=[],hot=[],zeroOnly=[],unsafe=[],maxDelay=0,ex=null;
let A=new Uint16Array(limit+2),B=new Uint16Array(limit+2);
for(let k=0;k<g.length-1;k++){
 // merge gaps g[k],g[k+1] -> remove prime P[k+1]
 let j0=k,j1=k,A0=A,B0=B;A0[0]=g[k]+g[k+1];let cooled=-1,first=-1;
 for(let d=0;d<=limit;d++){
  let M=0,N=g.length-1-d;
  for(let j=j0;j<=j1;j++)M=Math.max(M,A0[j-j0]);
  if(j0===0&&A0[0]>1&&first<0)first=d;
  if(d>=D&&M<=1){cooled=d;break}
  if(d===limit||N<=1)break;
  let a=Math.max(0,j0-1),b=Math.min(j1,N-2);
  for(let j=a;j<=b;j++){let x=j<j0?R[d][j]:A0[j-j0],y=j+1>j1?R[d][j+2]:A0[j+1-j0];B0[j-a]=Math.abs(x-y)}
  [A0,B0]=[B0,A0];j0=a;j1=b;
 }
 if(first>=0)hot.push([P[k+1],first,cooled]);
 if(cooled<0)bad.push([P[k+1],first]);
 else {hist[cooled]=(hist[cooled]||0)+1;if(cooled>maxDelay){maxDelay=cooled;ex=[P[k+1],k]}}
 if(first<0&&cooled<0)unsafe.push(P[k+1]);
}
return{X,primes:P.length,D,maxs:maxs.slice(0,D+3),hist,bad,hot,unsafe,maxDelay,ex}
}
console.log(census(1000000,114));
console.log(census(10000,60));
```

One independent check of the 677-deletion example is to retain P[i] unless i is 4 mod 116 and i>=4 and i<length(P)-1; take their half-gaps and compute literal rows until binary. Because the last available row is binary, later left entries stay binary by induction. The full prime list is obtained by the exact Eratosthenes sieve, not probabilistic primality.

## 4. Three distinct archive lenses

- [Gaussian–Farey triangular light-cone synthesis](https://github.com/eliottcassidy2000/math/commit/5c11248f3481e8c17027a2a070953d6df2c995b1) gives a geometric prompt for retaining the dependency boundary.
- [Collatz fork prime-power defects via norm transport](https://github.com/eliottcassidy2000/math/commit/000c9a20216ae98fec0d3fbc9efe12a786c30bdd) distinguishes a named localized perturbation from global failure.
- [Sparse separated Pollock bank with deletion tolerance](https://github.com/eliottcassidy2000/math/commit/3fabb54c91b1e439cd33201fe4d50346a0e83c7c) suggests proving a simultaneous deletion guarantee, instead of reporting only isolated successful instances.
- Independent numeral 114: [Erdős #151 degree-nine no-touch triangle-exchange allowance](https://github.com/eliottcassidy2000/math/commit/c3cd790fdf1b653d209543c19328c82ec716b942) also has a sharp finite bound at 114 in its stated restricted setting (do not infer a shared theorem).

The remaining infinite question is to force binary cooling or an equivalent persistent wall invariant for actual prime prefixes without importing a finite-depth certificate from a known larger board. Sparse omissions provide a useful stress test for any such proposed invariant.
