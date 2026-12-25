# Exact moving factor-three bands on both Collatz rails, without a height scan

2026-12-25. Extends [moving-band enumeration and largest rotation gap](https://github.com/eliottcassidy2000/each-problem/commit/d1203cd078371d15660a8e75aa52af6934c71ed1), [complementary signed addresses](https://github.com/eliottcassidy2000/each-problem/commit/177af2e0412d9dae71c625507fa9b55b9ee76826), and [ordinal high-segment theorem](https://github.com/eliottcassidy2000/math/commit/4bf4072d4c26a3416c6713e5f3de4ff9ac19930b). This is an exact finite moving-band algorithm for the narrow factor-three boundary, not an all-height duration bound.

Use T_s(x)=x/2 if even, (3x+s)/2 if odd, s=+1 or -1, on positive integers. For a word of length h let K_i be its cumulative odd count and A_i the plus-rail integer intercept. Then both rails have y_i=(3^{K_i}x+s A_i)/2^i. The sign changes the intercept, not the coefficient.

## 1. A sufficient exact spacing certificate

For all 1<=d<=h, check the two nearest powers 3^k to 2^d on either side:

    (3X-1)|3^k-2^d| > h max(3^k,2^d).

This implies |k ln3-d ln2|>h/(3X-1) for every integer k, since the two nearest logs are the only possible minimizers. Along any actual segment with all sites >=X, the absolute additive log correction on either rail is at most h/(3X-1) by |ln(1-1/(3y))|<=1/(3y-1). Thus all pairwise orders agree with the coefficient scores, and crossing the **specific ratio three** agrees as well (subtract or add ln3, hence shift k by one in the same spacing test). Equality of a positive-time coefficient ratio with three or with one is impossible by unique factorization. This elementary finite certificate holds in all cases computed below. Matveev's lower bound gives a polynomial horizon in X where it must hold, but explicit checking is much stronger at moderate heights.

## 2. Only h+1 candidate words, no 2^h or X scan

Put beta=ln2/ln3, r_i=3^ceil(i beta)/2^i in [1,3). Each i=0,...,h gives a different rotation phase, sorted by exact rational comparison. Any word whose coefficient log span is <ln3 lifts these phases to an arc of length <one turn. Its cyclic cut must be in one of the h+1 gaps. For cut at sorted index j, multiply all phases before j by 3, then divide every phase by the lifted phase at i=0. In integer terms

    K_i=ceil(i beta)+1[rank(i)<j]-1[rank(0)<j].

The successive differences are always zero or one because the arc width is <one turn. Every coefficient-span<3 word appears exactly once. Both coefficient extremum indices m,M are known: the least phase after the cut, and the last before the cut in cyclic order.

For each candidate word, the complete parity condition on x is the unique residue

    x = -s A_h * (3^K_h)^(-1) mod 2^h.

The affine formula and parity bijection establish equivalence, not merely a necessary integrality condition. The complete moving-height condition min y_i in [X,2X) is exactly a clipped interval: require all y_i>=X and y_m<=2X-1. This gives

    L=max_i ceil((X*2^i-s A_i)/3^K_i),
    U=floor(((2X-1)*2^m-s A_m)/3^K_m).

Spacing proves m and M are the actual extremum indices of every retained residue representative, and ratio<3 holds because it holds for the coefficient lift. Conversely any actual factor-three moving-band segment belongs to this bank. Count the representatives in [L,U] with two floor endpoints. The exact minimum ratio, if desired, occurs at one of the two extreme representatives: y_M/y_m is a fractional-linear monotone function of x. This is O(h^2) big-integer arithmetic per horizon, including all h+1 words, and does not scale linearly with X.

Existence is monotone in h: any shorter subsegment containing the actual minimum still belongs to the same moving-height bin. Thus one can binary search the maximal duration whenever the spacing certificate holds at the tested horizons. A zero count at h+1 rules out all longer segments, even beyond the certified precision, by that subsegment argument.

## 3. Complementary-address exclusion with a shared ordinal minimum

The two signed residues are negatives mod 2^h. Suppose the SAME word is physically realized on both rails with minima in [X,2X). Here the underlying integers are different and the two trajectories are independent; no assumption of a sign switch is made. Their starts x_+,x_- have positive sum divisible by 2^h. At the common coefficient minimum index m (which is physical on both rails by the spacing certificate),

    y_m^+ + y_m^- = 3^K_m (x_+ + x_-)/2^m >= 3^K_m 2^(h-m).

But the two minima sum to strictly less than 4X. Therefore a necessary condition for a shared word is

    3^K_m 2^(h-m) < 4X.

This improves the coarse start-address condition 2^h<12X because the coefficient at the minimum is at least 1/3 for this bank. In particular at any h with 2^h>=12X no mechanical word can occur on both rails, although either rail can separately realize one. If the minimum is the seed itself, the sharp necessary fence is 2^h<4X. This is an exact address obstruction, not a bound on single-rail duration.

## 4. Checked moving bands from 2^11 to 2^256

At h=k, the positive minimum ratios (same min/max witnesses, sometimes multiple seeds) independently agree with the direct moving-band scan for k=11..21. We additionally compute each rail's exact longest length H with ratio<3 and minimum in [2^k,2^(k+1)), and verify zero at H+1. The table counts distinct seeds, except the joint column which counts shared mechanical words. All calculations used BigInt, literal parity lifts and the rational spacing certificate above.

| k | plus seeds at k | minus seeds at k | shared words at k | plus H | minus H | plus terminal seeds | minus terminal seeds |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 11 | 20 | 23 | 12 | 15 | 17 | 1 | 1 |
| 12 | 24 | 22 | 13 | 16 | 15 | 1 | 2 |
| 13 | 25 | 25 | 14 | 18 | 18 | 1 | 1 |
| 14 | 24 | 26 | 15 | 18 | 24 | 1 | 1 |
| 15 | 30 | 29 | 16 | 20 | 18 | 1 | 2 |
| 16 | 30 | 27 | 17 | 22 | 25 | 1 | 1 |
| 17 | 34 | 31 | 18 | 23 | 20 | 1 | 1 |
| 18 | 30 | 37 | 19 | 21 | 21 | 1 | 2 |
| 19 | 37 | 36 | 20 | 24 | 25 | 1 | 1 |
| 20 | 39 | 37 | 21 | 25 | 26 | 1 | 1 |
| 21 | 38 | 38 | 22 | 24 | 26 | 4 | 1 |
| 24 | 46 | 41 | 25 | 28 | 27 | 1 | 2 |
| 32 | 60 | 55 | 33 | 44 | 35 | 1 | 3 |
| 48 | 85 | 89 | 49 | 57 | 53 | 1 | 1 |
| 64 | 119 | 122 | 65 | 72 | 73 | 1 | 1 |
| 96 | 176 | 171 | 97 | 103 | 101 | 1 | 3 |
| 128 | 249 | 238 | 129 | 134 | 134 | 3 | 1 |
| 192 | 356 | 364 | 193 | 204 | 201 | 1 | 1 |
| 256 | 471 | 483 | 257 | 262 | 267 | 2 | 1 |

Notably k=32 has plus H=44 and minus H=35. At k=256 the exact maxima are 262 and 267, respectively. The tests do not establish a uniform bound on H-k. Opposite signs frequently differ at the last horizon, despite the common phase bank. At k=256 the witnesses are:
{"n":"467342043788997021806161913715197175566887895072316191171324629012403057303538","lo":"166701417932085841261094160224430165403971296622349803201364160129086129069051","hi":"499061059456316643891638723288640733869523352794509526411956525219787835118578"}
{"n":"207499104930852322905853915651973095882177754401719339134770201707859579274439","lo":"130082797062130542570673751302853406151824294833336611487361507974117100463109","hi":"389434351094218101333661556674809693826824563775353590183691723495500056685582"}

## Exact replay
```js
function banks(X,h){
 const Z=1n<<BigInt(h),P=[1n],Q=[1n],T=[0],F=[Z];
 for(let i=1;i<=h+1;i++){P.push(P.at(-1)*3n);Q.push(Q.at(-1)*2n)}
 let k=0;
 for(let j=1;j<=h;j++){
   while(P[k]<Q[j])k++;T[j]=k;F[j]=P[k]*(Z/Q[j]);
   for(let l of [k-1,k]){let a=P[l],b=Q[j];if((3n*X-1n)*(a>b?a-b:b-a)<=BigInt(h)*(a>b?a:b))throw Error("spacing")}
 }
 let ord=Array.from({length:h+1},(_,j)=>j).sort((i,j)=>F[i]<F[j]?-1:1),rank=Array(h+1);
 ord.forEach((j,s)=>rank[j]=s);
 let inv3=(Z%3n===1n?2n*Z+1n:Z+1n)/3n,inv=[1n];
 for(let j=1;j<=h;j++)inv.push(inv.at(-1)*inv3%Z);
 const ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b;
 let counts=[0n,0n],joint=0,best=[null,null];
 for(let cut=0;cut<=h;cut++){
  let K=T.map((t,j)=>t+Number(rank[j]<cut)-Number(rank[0]<cut)),
    m=ord[cut],M=ord[(cut+h)%(h+1)],A=0n,As=[0n];
  for(let j=0;j<h;j++){let bit=K[j+1]-K[j];if(bit<0||bit>1)throw Error("word");A=bit?3n*A+Q[j]:A;As.push(A)}
  let valid=[false,false];
  for(let p=0;p<2;p++){
   let sign=p?-1n:1n,L=X;
   for(let j=1;j<=h;j++){let lower=ceil(X*Q[j]-sign*As[j],P[K[j]]);if(lower>L)L=lower}
   let U=((2n*X-1n)*Q[m]-sign*As[m])/P[K[m]],
     res=(-sign*A*inv[K[h]]%Z+Z)%Z,first=res+Z*ceil(L-res,Z);
   if(first>U)continue;valid[p]=true;
   let last=first+Z*((U-first)/Z);counts[p]+=(last-first)/Z+1n;
   for(let n of [first,last]){
    let lo=(P[K[m]]*n+sign*As[m])/Q[m],hi=(P[K[M]]*n+sign*As[M])/Q[M];
    if(!(lo>=X&&lo<2n*X&&hi<3n*lo))throw Error("bound");
    if(!best[p]||hi*best[p].lo<best[p].hi*lo)best[p]={n,lo,hi}
   }
  }
  if(valid[0]&&valid[1]){joint++;if(P[K[m]]*Q[h-m]>=4n*X)throw Error("complement fence")}
 }
 return {counts,joint,best}
}
for(let k of [11,12,13,14,15,16,17,18,19,20,21,24,32,48,64,96,128,192,256]){
 let X=1n<<BigInt(k),base=banks(X,k),result=[];
 for(let p=0;p<2;p++){
  let l=k,u=3*k;if(!base.counts[p])throw Error("base");
  while(l+1<u){let h=Math.floor((l+u)/2);if(banks(X,h).counts[p])l=h;else u=h}
  let end=banks(X,l),check=banks(X,l+1);if(check.counts[p])throw Error("not maximum");
  result.push([l,end.counts[p],end.best[p]]);
 }
 console.log(k,base.counts,base.joint,result);
}
```

Archive lenses: [physical interval sections](https://github.com/eliottcassidy2000/math/commit/24f98b5b055a0b2d08634283cd8fa72447517fce), [near-AP phase intervals](https://github.com/eliottcassidy2000/math/commit/fc5e928aeb760dffeca6c0c0765fca5e5576f312), [unbounded bridge tariff](https://github.com/eliottcassidy2000/math/commit/102ffd5c452216ae6cff69bbd60003bd704ab095). The exact marked compiler is a new way to study arithmetic of mechanical word addresses at huge scales, which is not captured by the circular gap width alone.