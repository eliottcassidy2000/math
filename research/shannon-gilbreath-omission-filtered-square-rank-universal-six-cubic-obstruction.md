# Filtered ordered omission rank and a universal six-omission cubic impossibility

The [exact universal parity carrier](https://github.com/eliottcassidy2000/math/blob/d843a4c4341f51c5500ed5fa00fe12b00181496a/research/shannon-gilbreath-ordered-omission-cube-exact-universal-rank.md) has dimension k²−k+2 for k ordered optional sites. Filtering to parity coefficient vectors that vanish on |U|>d gives the exact dimensions:
```
dim(V_k ∩ {degree≤d}) = (d+1)^2,   0≤d≤k−2;
dim(V_k ∩ {degree≤k−1}) = k²−k+1;
dim(V_k) = k²−k+2.
```
Here degree is Boolean polynomial degree, i.e. support of coefficient vector by subset size. This is a literal square-growth filtration inside the k-site higher-order cube, with a final boundary defect rather than the usual binomial counts. It is sharp on the spaced synthetic tape of the universal-rank theorem.

## Filtered dimension proof

Write P_j(U)=X^r_j(1+X)^(k−|U|) as before. Restrict each generating function to |U|>d. Let q=k−d−1 and p=q−1≥0. A linear relation is functionals ℓ_j on degree≤k polynomials, with Σ ℓ_j(P_j(U))=0 for every retained layer. Adjacent switches at the interior cut j imply exactly that ℓ_j annihilates all of
```
X^(b-r)(1+X)^(2+l+r),
 a=j−1, b=k−j−1, 0≤l≤a, 0≤r≤b, l+r≤p.
```
Indeed l and r are missing-site counts outside the swapped pair; the swap preserves the high layer. Conversely those tests guarantee the relation's value is constant on each retained layer, because all subsets of that size are connected by adjacent swaps.

Divide the displayed family by (1+X)^2. Its minimum exponent is b−min(b,p), maximum degree b+min(a,p). The span is the full consecutive monomial interval between them. Taking l=0 and varying r gives the lower triangular range up to X^b; taking r=0 and varying l gives the remaining upper triangular range. Therefore the interior rank of these constraints is 1+min(a,p)+min(b,p). These constraints act on separate functionals ℓ_j. The additional k−d equations, one per retained layer, are independent using ℓ_0: the P_0(X)=X^m(1+X)^(k−m) have distinct lowest exponents. Thus the high-layer restriction rank is
```
(k−d)+(k−1)+2 Σ_{a=0}^{k−2} min(a,p).
```
Subtract from the full rank k²−k+2 to get (d+1)^2. At d=k−1 only the single full-mask coefficient is removed; it is nonzero as a linear functional. At d=k no restriction. This proves the formula.

## Exact obstruction at the first cubic even width

Any degree-three integer pure failure table from a tape has parity coefficients supported on degree≤3. For k=5 or6 the filtered parity space is therefore only 16-dimensional. Exhaust all 65,536 parity words in that space, invert the Boolean Möbius transform over F2, then calculate the *integer* multilinear coefficients of their 0/1 representative b. Changing only the full height H adds (H−b_full) to the highest integer coefficient and preserves every other coefficient. Thus the necessary/sufficient condition for a cubic integer height table with that parity word and pure failure is:
- all integer coefficients of orders>3 other than the full one vanish;
- H=b_full−(full coefficient of b) is ≥2 (its parity is automatically correct).

The exact labelled counts for a **fixed order of the optional sites**, allowing the entire universal parity carrier, are
```
k=5: H=2:183; H=3:54; H=4:17; H≥5:0.
k=6: zero at every H≥2.
```
Since any integer omission tape has some order of its marked sites, the six-site result is a universal impossibility, not just a finite prime search: **every pure six-omission failure in any integer point tape has integer multilinear degree at least four**, strictly above the abstract lower bound three. The k=5 words are only parity-admissible, not necessarily realizable by integer heights; we do not claim any prime realization.

A completely separate census gluing integer cubic faces and filtering by the full parity syndrome reproduces the same counts. On the first128 actual prime prefixes with all six-deletion choices among the next16 sites, I also counted 163 pure six-omission failures, all integer degree6; five-omission pure failures: 233 (47 degree4, 186 degree5). Those actual-prime counts are corroboration, not part of the universal impossibility.

## Reproduction: exact filtered enumeration
```js
function lowBasis(k,d){
 const N=1<<k,pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
 let high=0n;for(let u=0;u<N;u++)if(pop(u)>d)high|=1n<<BigInt(u);
 let B=new Map(),L=new Map();
 for(let j=0;j<=k;j++){let F=Array(k+1).fill(0n);for(let u=0;u<N;u++){let r=pop(u>>j),z=k-pop(u);for(let t=0;t<=k;t++){let q=t-r;if(q>=0&&q<=z&&(q&z)===q)F[t]|=1n<<BigInt(u);}}
 for(let x0 of F){let x=x0;while(x&high){let i=(x&high).toString(2).length-1;if(B.has(i))x^=B.get(i);else{B.set(i,x);x=0n;break;}}
 while(x){let i=x.toString(2).length-1;if(L.has(i))x^=L.get(i);else{L.set(i,x);break;}}}}
 return [...L.values()];
}
function direct(k,d){const N=1<<k,pop=x=>{let n=0;for(;x;x&=x-1)n++;return n},B=lowBasis(k,d);
 const Z=B.map(x=>{let a=Array.from({length:N},(_,i)=>Number(x>>BigInt(i)&1n));for(let j=0;j<k;j++)for(let i=0;i<N;i++)if(i>>j&1)a[i]^=a[i^(1<<j)];let r=0n;for(let i=0;i<N;i++)if(a[i])r|=1n<<BigInt(i);return r;});
 let x=0n,counts={},ex={};for(let i=0;i<2**B.length;i++){if(i){let j=31-Math.clz32(i&-i);x^=Z[j];}let v=Array.from({length:N},(_,j)=>Number(x>>BigInt(j)&1n)),a=v.slice();for(let j=0;j<k;j++)for(let m=0;m<N;m++)if(m>>j&1)a[m]-=a[m^(1<<j)];if(a.some((x,i)=>i!==N-1&&pop(i)>d&&x!==0))continue;let H=v[N-1]-a[N-1];if(H>=2){counts[H]=(counts[H]||0)+1;ex[H]??=v.slice(0,-1).concat(H);}}
 return {k,d,dim:B.length,counts,ex};
}
const a=direct(5,3),b=direct(6,3);
if(a.dim!==16||b.dim!==16||JSON.stringify(a.counts)!=='{"2":183,"3":54,"4":17}'||Object.keys(b.counts).length)throw Error("filtered census");
```

The previous geometric pentagon/octahedron exclusions emerge as just the top slice of this stronger filtration. The structure directly links the marked binary square, triangular index counts, and tournament tiling phases: a truncation through degree d retains exactly a (d+1)×(d+1) square of independent parity bits for sufficiently many marked omission sites, rather than a full Boolean cube. No assumption about primality or prime-gap distributions enters this rank and obstruction.
