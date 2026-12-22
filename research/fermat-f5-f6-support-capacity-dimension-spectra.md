# Fermat F5/F6 compatible-sector spectra: exact support costs and anchor dimensions

2026-12-22. Extends [Littlewood's F6 sector packing](https://github.com/eliottcassidy2000/math/commit/9c2ef4c67e5b9ce3908917a91f70e476c462e8ad), [Shannon's F5 cube criterion](https://github.com/eliottcassidy2000/math/commit/48d4c52564f77357f9802ffb793ce79ac20d938a), and [our B2 support-to-dimension theorem](https://github.com/eliottcassidy2000/math/commit/0ee40c7b059105a83620c63300f95de450d5e865). We give the exact support-capacity geometry of the actual compatible fibers, not just their largest size or denominator. These are common-anchor sets, with arbitrary polynomial degree allowed, not a finite Fermat-prime proof.

## 1. Support principle

For B>=4, M=B^n+1, the antiperiodic cube of clean words has vertex labels sum_i b_i B^i, b_i in {0,1}, modulo M; the common anchor fraction of a full anti-word is (w+1/(B-1))/M. For a pure prime q sector, labels in one residue fiber modulo M/q are mutually compatible; for a joint CRT product, each sector varies on its own disjoint named digit support, by the exact support-packing theorem.

For a finite compatible image set, let s be the number of mixed positions in its n-bit part. The common anchor must be antipodal in those s named lanes, with fixed first bits; every other lane remains an independent free binary sequence. Hence its anchored Cantor dimension is (n-s)/n log_B 2. Minimizing mixed support among all required image sets gives the exact maximum dimension for the corresponding capacity test (finite union of anchor sets). Every such finite label set can be realized as the image of some polynomial over its primary field(s) via interpolation; no low-degree assertion is made.

## 2. F5, base four: full exact large-sector capacity ladder

M=2^32+1=641*6700417, B=4,n=16. The varying large-prime sector uses residues modulo 641. For a support mask S, define C_S(r)=#{T subset S : sum_(i in T) 4^i = r mod641}. Then
    C_empty(r)=1[r=0];
    C_S(r)=C_(S-i)(r)+C_(S-i)(r-4^i), i in S.
Thus C(s)=max_{|S|=s,r} C_S(r) is the exact maximum cardinality of a compatible pure large-sector image using at most s mixed positions. The sum can preserve fewer than s mixed positions; monotonicity of capacity means this does not change the threshold interpretation.

Exhaustive mask convolution through all 65,536 supports gives
    s:     0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16
    C(s):  1 1 1 1 2 2 3 4 5 7  9 12 16 23 35 56 105.
Thus the pure large-sector compatible-anchor spectrum for k image values is exactly (16-min{s:C(s)>=k})/32 for 1<=k<=105, and empty beyond. For the small sector the two-point support minimum is 13 and capacity two, by Shannon's orbit census, so its dimension is 3/32. As proved there, the two sectors cannot vary simultaneously.

At full support the 105 maximum occurs exactly at 32 residues, all in one orbit of the *affine* negacyclic action r->4r+1 mod641, starting at 94. Indeed rotate the base-four word and complement the wrapped bit to obtain this action (4^16=-1 mod641), so the 32 maximizing residues follow from one named orbit, not a bare numerical echo of the 32 signed small-sector differences.

Replay:
```js
const p=641,n=16,N=1<<n,w=[1];
for(let i=1;i<n;i++)w[i]=4*w[i-1]%p;
const dp=new Uint16Array(N*p),pc=new Uint8Array(N),cap=Array(n+1).fill(0);
dp[0]=1;cap[0]=1;
for(let s=1;s<N;s++){
 let t=s&-s,i=31-Math.clz32(t),u=s^t;pc[s]=pc[u]+1;
 for(let r=0;r<p;r++){
  let z=dp[u*p+r]+dp[u*p+(r-w[i]+p)%p];
  dp[s*p+r]=z;cap[pc[s]]=Math.max(cap[pc[s]],z);
 }
}
if(cap.join()!=="1,1,1,1,2,2,3,4,5,7,9,12,16,23,35,56,105")throw Error("capacity");
let R=[];for(let r=0;r<p;r++)if(dp[(N-1)*p+r]===105)R.push(r);
let orb=[],a=94;do{orb.push(a);a=(4*a+1)%p}while(a!==94);
if(R.length!==32||orb.length!==32||!orb.every(x=>R.includes(x)))throw Error("orbit");
```

## 3. F6, base sixteen: exact small-support spectrum of the surviving sector

M=2^64+1=274177*67280421310721, B=16,n=16. The small-prime phase sector is inactive, so the large sector is grouped by binary-word residues modulo 274177. Enumerating the 65,536 words and all subsets of each fiber (fiber size at most four) gives minimum mixed-position counts
    k=1,2,3,4:  s_min=0,7,11,14.
The numbers of attaining unordered subsets at k=2,3,4 are 8192,1024,128 respectively. The exact anchor dimensions for k=2,3,4 are therefore
    9/64, 5/64, 2/64.
For example the mask sets [8,34323], [68,12440,35065], [290,6476,11840,40791] attain the three support costs. Bits are numbered from the units place. These are actual subset-support minima, not an inference from the 160 four-fiber count alone.

## 4. F6, base four: exact joint-sector spectrum

Now n=32 and B=4. Littlewood's 128 small-prime differences fall into two negacyclic orbits of weights 17 and 20. Their complement boards have respectively 15 and 12 free sites. For each representative enumerate only its complementary binary words grouped modulo 274177 and check the union of mixed sites inside each fiber. The exact outcomes are:

| small-prime support | large sector k=2 | k=3 | k=4 |
|---:|---:|---:|---:|
|17|6|10|13|
|20|9|impossible|impossible|

These are incremental support costs, with numbers of minimizing unordered subsets 2048,128,8 in the first row and 8 at k=2 in the second. The base-four pure large-sector double threshold is strictly smaller still: enumerate signed supports of weights 1..5 for vanishing residue modulo 274177. No weights 1..4 work; exactly 192 signed words of weight5 work (96 after identifying global sign). E.g. 1-4-4^3+4^26-4^30=0 mod274177. This is the large sector's exact two-value support threshold, not a constraint on the small sector.

A jointly varying two-sector image has small-sector size exactly two, with large-sector size 2,3 or4. Disjoint support additivity and the table imply minimum total mixed support 23,27,30 for image size 4,6,8 respectively. The weight-20 branch is never better. Consequently the exact maximizing anchor dimensions for joint cardinalities >=4, >=5 or6, >=7 or8 respectively are
    9/64, 5/64, 2/64,
with no joint image exceeding eight.

Surprisingly these are exactly the three dimensions of the base-sixteen pure large sector from section 3. In both pictures the minimal support leaves 9,5,2 free positions, and the full antipodal radix blocks have the same logarithmic size (16 log 16=32 log 4). This equality is proved by the independent finite support counts; we do not claim a digit-position bijection between the base-four complementary charts and base-sixteen boards.

For the base-four pure sectors, the exact two-value dimensions are 15/64 for small (support17), and 27/64 for large (support5). Thus joint mixing imposes a precise positive dimension cost even though both individual sectors can vary.

## 5. Reproducible support checks

For sections 3/4 use the following exact support census on a list of weights reduced modulo p of length n<=16.
```js
function support(weights,p,kmax){
 const n=weights.length,N=1<<n,code=new Int32Array(N),groups=new Map();
 const pc=x=>{let r=0;for(;x;x&=x-1)r++;return r};
 const best=Array(kmax+1).fill(n+1),ct=Array(kmax+1).fill(0);
 for(let s=0;s<N;s++){
  if(s){let t=s&-s;code[s]=(code[s^t]+weights[31-Math.clz32(t)])%p}
  if(!groups.has(code[s]))groups.set(code[s],[]);groups.get(code[s]).push(s);
 }
 for(let f of groups.values())for(let s=1;s<(1<<f.length);s++){
  let k=pc(s),a=N-1,b=0;
  for(let j=0;j<f.length;j++)if(s>>j&1){a&=f[j];b|=f[j]}
  let d=pc(a^b);
  if(d<best[k]){best[k]=d;ct[k]=1}else if(d===best[k])ct[k]++;
 }
 return {best,ct};
}
function powers(B,n,p){let a=[1];for(let i=1;i<n;i++)a.push(a[i-1]*B%p);return a}
const p=274177;
const w=powers(4,32,p);
const c17=[2,11,12,14,17,20,22,23,24,25,27,28,29,30,31];
const c20=[1,2,7,11,12,16,24,26,27,29,30,31];
console.log(support(powers(16,16,p),p,4));
console.log(support(c17.map(i=>w[i]),p,4));
console.log(support(c20.map(i=>w[i]),p,4));
// the arrays above
let cnt=[];
for(let k=1;k<=5;k++){
 let c=0;
 function rec(i,r,sum,started){
  if(r===0){if((sum%p+p)%p===0)c++;return}
  for(let j=i;j<=32-r;j++){
   rec(j+1,r-1,sum+w[j],true);
   if(started)rec(j+1,r-1,sum-w[j],true);
  }
 }
 rec(0,k,0,false);cnt.push(c);
}
if(cnt.join()!=="0,0,0,0,96")throw Error("signed minimum");
```

## Fresh historical mechanisms

* [April ranked subset-sum convolution for the alpha decomposition](https://github.com/eliottcassidy2000/math/commit/52ea1bd6d97c1b2c57364c054c3aeb8fcda91b76): carry the support cardinality along the convolution, rather than just evaluating its total count.
* [March tiling-fiber orbit-stabilizer vocabulary](https://github.com/eliottcassidy2000/math/commit/c5e3b376d181c03254c8e7ffdae50cf7c009ad98): a maximal fiber's multiplicity can have an actual orbit explanation; here the affine rotation witnesses precisely the 32 maximizing residues.
* [July LRC plus/minus fibration](https://github.com/eliottcassidy2000/math/commit/a0e8d9a18b00e6038e360d4bf4aba9a83fb81603): independent covers at the base need not lift coherently to named sections. The present dimension costs retain the shared physical support before taking the CRT product.

These finite-sector spectra and dimension equalities are compatible with, but do not prove, the assertion that there are exactly five Fermat primes.
