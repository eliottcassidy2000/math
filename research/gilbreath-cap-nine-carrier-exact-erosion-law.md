# Exact erosion laws for the 30- and 32-site Gilbreath carriers

The [cross-depth closure doublet](https://github.com/eliottcassidy2000/math/blob/419f128a0baa363ea74db75acb0f02d8ab2edd52/research/gilbreath-cap-nine-cross-depth-closure-doublet.md) fixes eight translated physical supports. [Euler's antichain census](https://github.com/eliottcassidy2000/math/blob/580ca72e9db23b8a760003116cd28e84a0357a0e/research/euler-gilbreath-cross-length-maximal-word-antichains.md) stopped at length 24. Removing that truncation, **each 30-site support has one length-25 word and none longer; each 32-site support has one length-26 word, three length-25 words, and none longer.** The full maximal antichains have 9 and 32/33 members, respectively. In particular every length-24 word on the larger supports extends, versus only two of four on the smaller supports.

There is a sharper distinction after thinning. Independently retain physical sites with probability q. At length 24 the larger carrier always has the greater survival probability for 0<q<1. At length 23 the smaller carrier wins for q<√2−1, the larger wins for q>√2−1, with one interior tie. Counting words alone does not predict this: the smaller carrier starts with eight length-23 words versus seven.

For the pinned carrier lists, the 51-word length-two supports have 8 maximal length-two generators and 2 maximal length-one generators; the 50-word supports have 7 and 4. This reverses the assignment (but not the multiset of antichain sizes) in the capped note. The direct enumeration was cross-checked against the independent full wheel catalogue, with translated coordinates, for every length through 26.

## Proof and exact signatures

A word is a sequence of selected sites in the given translated support, with positive half-gaps at most 9. On successive triples of half-gaps read D(a,b,c)=||a−b|−|b−c||. Require D≡0 mod 3 and adjacent D values unequal. A length-L word has L+4 sites; any longer word contains a length-L word as a consecutive truncation. This uses the same raw lane-0 cap-nine convention as the wheel catalogue. It is not sufficient that the individual sites survive for the corresponding primes to be consecutive.

Expand the indicator that at least one length-L mask survives as 1−∏(1−indicator(mask survives)). In the Boolean ring for site indicators, multiplication of monomials is physical set union, not multiplication of numbers of words. Thus one can maintain a sparse union ledger, and collect its signed coefficients c_k by union size. For independent retention the answer is P_L(q)=Σ c_k q^k. Bracket-free multiplication of the complementary factors is a finite analogue of the pentagon observation: the composition is coherent only because it preserves the joint overlap data; replacing each factor by its marginal before gluing changes the result.

| L | c_k on 30 sites (k:coefficient) | c_k on 32 sites |
|---|---|---|
| 24 | 28:4,29:-3 | 28:5,29:-3,30:-1,31:-1,32:1 |
| 23 | 27:8,28:-10,29:3 | 27:7,28:-6,29:-1,31:1 |
| 22 | 26:11,27:-17,28:8,29:-1 | 26:10,27:-9,28:-1,30:1 |

For 32 minus 30, the differences are
* L=24: q^28(1−q)(1+q−q³), strictly positive.
* L=23: q^27(1−q)²(q²+2q−1), giving the exact `√2−1` crossing in the old square-diagonal coordinate `(1+q)²=2`.
* L=22: q^26(q−1)(q³+2q²−7q+1). The cubic is strictly decreasing on (0,1), since its derivative there is less than 3+4−7=0. It has one root in that interval, with the smaller carrier winning below it and the larger above.

The same ledger has two exact non-Bernoulli reads. With exactly r deleted sites, the number of deletion sets retaining a witness is Σ c_k binom(n−k,r), with n the carrier size. For primes in a fresh wheel S all greater than the support diameter, support size and 11, the number of fresh phase classes retaining a witness is Σ c_k∏_(p∈S)(p−k), since all shifted offsets remain distinct mod p and the progression step 2310 is invertible. Multiply by the count of small phase classes retaining the entire carrier if imposing that conditioning. No independence between sites is assumed for this wheel identity. The signed coefficients collapse by size only above the diameter; at smaller primes keep the individual set labels, as in the [earlier compression law](https://github.com/eliottcassidy2000/math/blob/1a306e444de0c8f83bcb787d0a0ab855583fcf6c/research/gilbreath-length24-wheel-compression-exact-phase-law.md).

This separates physical deletion support, the lattice of union overlaps, and the chosen averaging law. The [composite-fence modulus](https://github.com/eliottcassidy2000/math/blob/94e94f4db26c8491587b907dc410f2a941192c26/research/gilbreath-cap-nine-span330-minimum-blocker-modulus.md) is a different optimization: there the primes can delete several aligned holes below the diameter. For consecutive prime realization one still needs the omitted sites in each window to be composite and the chosen ones to be prime.

## Replay

First run the cross-depth closure replay to obtain `b.lead[8][3]` and `b.lead[7][3]`. The local enumeration below contains no depth assumption: up to n−4 layers are possible. An extra one-step extension must add exactly one site below the least index or above the greatest, not insert a site between ends. The range alignment can be checked by filtering `make(L)` via translated site containment for every L≤26; this gives exactly the same counts.

```js
function audit(U,Lmax=24){
 const A=Array.from({length:Lmax+1},()=>[]);
 const D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c));
 function extend(i,g,m){
   if(g.length>=4) A[g.length-3].push(m);
   if(g.length===Lmax+3)return;
   for(let j=i+1;j<U.length&&U[j]-U[i]<=18;j++){
     const h=(U[j]-U[i])/2, a=g.at(-3),b=g.at(-2),c=g.at(-1);
     if(g.length>=2){const d=D(b,c,h);if(d%3||g.length>=3&&d===D(a,b,c))continue;}
     extend(j,[...g,h],m|(1n<<BigInt(j)));
   }
 }
 for(let i=0;i<U.length;i++)extend(i,[],1n<<BigInt(i));
 return A;
}
function pop(m){let i=0;while(m){m&=m-1n;i++;}return i}
function bin(n,k){if(k<0||k>n)return 0n;let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n+1-i)/BigInt(i);return r}
function spectrum(A,n,l){
 const C=new Map();
 for(const w of new Set(A[l])){
   const v=new Map(C);
   for(const [m,c] of C) v.set(m|w,(v.get(m|w)||0n)-c);
   v.set(w,(v.get(w)||0n)+1n);C.clear();
   for(const [m,c] of v)if(c) C.set(m,c);
 }
 const s=Array(n+1).fill(0n);
 for(const [m,c] of C)s[pop(m)]+=c;
 return [C.size,s,Array.from({length:n+1},(_,r)=>s.reduce((a,c,k)=>a+c*bin(n-k,r),0n))];
}
for(const j of [8,7]) for(const U of b.lead[j][3]){
 const A=audit(U,U.length-4), deep=A.findLastIndex(a=>a.length);
 const G=A.map((X,l)=>X.filter(m=>!(A[l+1]??[]).some(w=>{
  if((m&w)!==m)return false;const d=m^w;return d<(m&-m)||d>m;
 })).length);
 const total=G.reduce((a,b)=>a+b);
 if(j===8 ? deep!==25||A[25].length!==1||total!==9 :
     deep!==26||A[26].length!==1||A[25].length!==3||total!==(A[2].length===51?32:33))
   throw Error("uncapped antichain");
 const out=[24,23,22].map(l=>spectrum(A,U.length,l)[1]
    .map((v,k)=>v?`${k}:${v}`:"").filter(Boolean).join(","));
 const want=j===8?["28:4,29:-3","27:8,28:-10,29:3","26:11,27:-17,28:8,29:-1"]:["28:5,29:-3,30:-1,31:-1,32:1","27:7,28:-6,29:-1,31:1","26:10,27:-9,28:-1,30:1"];
 if(out.join("|")!==want.join("|"))throw Error("union ledger");
}
```

The deepest gap strings, up to reversal, are `9693969993999399699399633933` and `37321518151876267848784812373`. Scope: exact on these eight wheel carriers, not an infinite cutoff on prime runs.
