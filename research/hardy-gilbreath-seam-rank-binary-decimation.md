# Divide-and-conquer rank for a Gilbreath seam, with holes allowed

[Erdős's mixed-depth retirement theorem](https://github.com/eliottcassidy2000/math/blob/c40b857ed85875d4080385eb78962d1014663d49/research/erdos-gilbreath-mixed-depth-overlap-exact-retirement.md) reduces the remaining read budget to the rank of a clipped Pascal matrix. That rank can be computed **without forming the matrix**. This also tolerates missing sites in the free seam, provided the remaining coordinates are independent.

Over F₂ let D denote adjacent XOR. For a length-N input with arbitrary free support A, track (r,c): the rank after s rows, and whether the all-ones output belongs to the image. At s=0 the answer is (|A|, A is the whole row). An empty output has answer (0,true). Split the free sites into even and odd subrows, compress their addresses by two, and recursively compute (r0,c0),(r1,c1) at depth floor(s/2). Then
```
 s even: (r0+r1,             c0 AND c1)
 s odd:  (r0+r1−[c0 AND c1], c0 OR c1).
```

Proof: D² is the unweighted endpoint XOR two sites apart, hence after an even number of rows the parity subrows are independent. One final D kills exactly the constant vector when that vector was present. The preimages of the all-ones row are exactly the two alternating words: one parity subrow must supply all ones, while the other supplies zero. This proves the OR rule as well as the rank loss. The recursion uses O((N+|A|) log(s+1)) work for s>=1 with support lists. The exact number of additional named reads equals r: a row basis suffices and fewer reads leave a nontrivial kernel in the output.

The extra bit is essential even at equal ambient length and depth. For length 4, at depth 1 the supports {0,3} and {0,2} both have rank 2. The second image contains 111 (the two generators are 100 and 011), the first does not (its generators are 100 and 001). At depth 2 the ranks are respectively 2 and 1. The state remembers this difference rather than just the dimensions.

This is binary XOR on a certified {0,2} seed, not arithmetic cooling on unknown integer prime fronts.

```js
function fast(n,s,A){
 if(s>=n)return [0,true];
 if(!s)return [A.length,A.length===n];
 const L=fast(Math.ceil(n/2),s>>1,A.filter(i=>!(i&1)).map(i=>i>>1));
 const R=fast(n>>1,s>>1,A.filter(i=>i&1).map(i=>i>>1));
 if(!(s&1))return [L[0]+R[0],L[1]&&R[1]];
 return [L[0]+R[0]-Number(L[1]&&R[1]),L[1]||R[1]];
}
function slow(n,s,A){
 const V=new Map(),push=(x,save)=>{while(x){const b=x&-x;if(V.has(b))x^=V.get(b);else {if(save)V.set(b,x);return false;}}return true;};
 for(const k of A){let a=Array.from({length:n},(_,i)=>+(i===k));for(let j=0;j<s;j++)a=a.slice(1).map((x,i)=>x^a[i]);push(a.reduceRight((z,x)=>2n*z+BigInt(x),0n),true);}
 return [V.size,push((1n<<BigInt(n-s))-1n,false)];
}
let checks=0;
for(let n=1;n<=10;n++)for(let s=0;s<=n;s++)for(let m=0;m<1<<n;m++){
 const A=Array.from({length:n},(_,i)=>i).filter(i=>m>>i&1);
 if(fast(n,s,A).join()!==slow(n,s,A).join())throw Error([n,s,m]);checks++;
}
if(checks!==20480)throw Error(checks);
```

## Recover a named optimal read, not just the budget

Let T(k) be the rank of the first k physical output ports, with T(0)=0. Their dependence cones lie in the first k+s input sites. Consequently T(k) is exactly the decimation rank for the clipped input of length k+s and support A∩[0,k+s). The next physical port contributes a new bit precisely at a jump of T. The j-th port of the canonical left-to-right optimal bank is therefore the least k with T(k)>=j, minus one for zero-based indexing. Binary search finds this port without forming the Pascal matrix or listing the preceding pivots. This applies at every prime using [Gauss's prime-ary rank recursion](https://github.com/eliottcassidy2000/math/blob/ac4895eb38e437a0c81f3320faf1657612755398/research/gauss-gilbreath-p-ary-clipped-pascal-rank-jump.md). For one support interval, [the memoized interval recursion](https://github.com/eliottcassidy2000/math/blob/d9cd3a27b4aa7af5b449f240cd8cde1a6ddbbf35/research/gilbreath-mixed-depth-seam-logarithmic-exact-rank.md) gives O(log N · log(s+2)) arithmetic work per selected port. The same bank serves arbitrary target rows in the image, not just the all-cold transcript.

Append the following to the definition of fast above (omit the earlier test driver). It compares each selected address to the pivot obtained by scanning explicit rows in order.

```js
function rankThrough(n,s,A,k){
 if(!k)return 0;
 return fast(k+s,s,A.filter(i=>i<k+s))[0];
}
function kth(n,s,A,j){
 if(j<1||j>rankThrough(n,s,A,n-s))throw Error("invalid ordinal");
 let a=1,b=n-s;
 while(a<b){const k=Math.floor((a+b)/2);
 if(rankThrough(n,s,A,k)>=j)b=k;else a=k+1;}
 return a-1;
}
let count=0;
for(let n=1;n<=9;n++)for(let s=0;s<=n;s++)for(let m=0;m<1<<n;m++){
 const A=Array.from({length:n},(_,i)=>i).filter(i=>m>>i&1);
 const cols=A.map(k=>{let a=Array.from({length:n},(_,i)=>+(i===k));
 for(let j=0;j<s;j++)a=a.slice(1).map((x,i)=>x^a[i]);return a;});
 const B=new Map();let j=0;
 for(let i=0;i<n-s;i++){
  let x=cols.reduceRight((z,a)=>2*z+a[i],0);
  while(x && B.has(x&-x))x^=B.get(x&-x);
  if(x){B.set(x&-x,x);if(kth(n,s,A,++j)!==i)throw Error([n,s,m,i]);count++;}
 }
 if(j!==rankThrough(n,s,A,n-s))throw Error("rank");
}
if(count!==25055)throw Error(count);
```
