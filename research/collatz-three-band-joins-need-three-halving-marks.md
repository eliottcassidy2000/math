# Three-band Collatz joins need at least three changed halving marks

**Proved:** If two different positive odd trajectories on either signed rail
(3x+1 or 3x−1) stay in [m,8m), meet at the same target, have the same
odd length, and spend the same total number of halvings, their cumulative
halving words differ at **at least three internal marks**. This excludes
one class of joins, not cycles and not unequal budgets.

This combines the [corrected one-seam denominator](https://github.com/eliottcassidy2000/math/blob/6fb0597d8943fbf6e8cd0a696b17c52b8698b79e/research/collatz-signed-internal-halving-seam-sharp-ternary-collar.md)
with the [adjacent-seam counterexample at unrestricted exponents](https://github.com/eliottcassidy2000/abstract-structures/blob/ef776dbb8c6131c7d08704dc87996312bc1876ba/abstract-concepts/collatz-two-adjacent-seams-collar-and-index-check.md).
As in the [marked comparison atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/6e93567e1aac35ed02749e045a8515e070bc1701/concepts/shared-height/two-band-collatz-phase-population-transfer.md),
keep the chronological marks before pooling. The extra invariant is
the *distance* between changed marks, not merely their number.

## The two-mark separation law

Write A_l for the cumulative halving mark through step l. The two
words agree except at indices i<j, where t=j−i. Equal total halving
count and equal target make the difference of starting sites, up to
sign, exactly

    [3^t (2^A'_i − 2^A_i) + (2^A'_j − 2^A_j)] / 3^(j+1).

Consequently, the last movement e=A'_j−A_j must be even and satisfy
`2*3^(t-1) | e`: the first summand is divisible by 3^t,
so too is the second, and ord_(3^t)(2)=2*3^(t−1) by LTE.
If each exponent is at most K then |e|<=K−1, since the next cumulative
mark agrees in both words. Thus distance t>=2 is impossible at K<=6,
irrespective of start, target, sign, or height. A single edited mark
requires a nonzero multiple of 2*3^i, so cannot work at K<=6 either.

For adjacent marks use local exponent triples (a,b,c) and (A,B,C),
with equal sums. After removing the power of two from the common prefix,
the relevant numerator is

    N = 3(2^A − 2^a) + 2^(A+B) − 2^(a+b).

The earliest edit index obeys `i <= v3(N)−2`.
The enumeration at K=3 has maximum valuation 2, so there is no pair.
At K=4 the maximum is 3, and the six cases, up to exchange, are
`(a,3,c) vs (a+1,4,c−2)` with a=1,2,3 and c=3,4.
They can only start at the first mark. The exact replay checks this
six-case assertion directly, not just its maximal valuation.
Larger caps give new configurations: at K=7 a separated pair first
appears, and at K=9 the separated pair can reach mark 4 while the adjacent
pair cannot pass mark 3.

## Why the viable K=4 cases still escape three bands

Confinement to [m,8m) forces each positive odd halving exponent to be
at most four, since 3x+1<24m+1<=32m for m>=1. For a surviving K=4 template,
call y the common target of the three edited steps (before any common
suffix), and put u=2^(c−2)y. The first branch contains the vertex after
its first edited step, (32u−11*sigma)/9. The second contains its
last parent, (u−sigma)/3. Here sigma=+1 or −1 is the signed rail.
Their ratio is

    (32u−11*sigma)/(3u−3*sigma).

It exceeds 8 on both rails: this is equivalent to 8u+13*sigma>0,
and u>=2. On the plus rail the ratio exceeds 32/3, which is the sharp
infimum for the set of all cap-four two-mark joins. For sharpness use
133 and 241. The roots 307 and 305 reach 65. Keeping the target in
the same odd class modulo 81 preserves the exponents and the property
that both starts admit a predecessor. As targets grow, the marked
vertices are asymptotic minimum and maximum, with slopes 2/3 and
64/9 respectively. The finite +1 terms are why the infimum is not
attained. The minus rail's claim here is the strict three-band exclusion,
not a sharp unrestricted finite ratio.

## Sharp at exactly three marks

Both rails attain the three-mark cutoff. The words 1313 and 2321
have cumulative lists (1,4,5,8) and (2,5,7,8). Their actual odd paths are:

    plus:  1171 -> 1757 -> 659 -> 989 -> 371
           1169 ->  877 -> 329 -> 247 -> 371
    minus:  365 ->  547 -> 205 -> 307 -> 115
            367 ->  275 -> 103 ->  77 -> 115

All sites are respectively in [247,1976) and [77,616); both joins are
fresh and both starts on either rail admit a further predecessor.
The weighted carry difference is 9·2+3·16+96=162, so the
starting gap stays exactly 162/81=2. Raising either target by any
nonnegative multiple of 486 keeps both starts odd and prime to 3.
For the first path the largest vertex is the first successor,
of slope 128/27 in the target; for the second path the smallest is
its last parent, of slope 2/3. The displayed finite examples have
these extrema and the slope ordering preserves them (ties have
constant differences). The ratio approaches 64/9<8, so this
sharpness persists arbitrarily high.

## Exact replay

For separated marks, only two disjoint exponent pairs can change.
Both have fixed sum, and only the sum of intervening unchanged exponents
enters the numerator. The replay exhausts those sums and all adjacent
triples, independently checks the six K=4 shapes, and produces real
odd joins with two eligible starts for each positive maximum.

```js
const p=x=>1n<<BigInt(x);
function table(K) {
 const M=new Map();
 function record(t,n,w,v) {
   if(!n)throw Error("identical map");
   let k=0;for(let x=n;x%3n===0n;x/=3n)++k;
   const depth=k-t-1, prior=M.get(t);
   if(!prior||depth>prior.depth)M.set(t,{depth,w,v});
 }
 for(let a=1;a<=K;a++)for(let b=1;b<=K;b++)for(let c=1;c<=K;c++)
 for(let A=a+1;A<=K;A++)for(let B=1;B<=K;B++){
   const C=a+b+c-A-B;if(C<1||C>K||a+b===A+B)continue;
   record(1,3n*(p(A)-p(a))+p(A+B)-p(a+b),[a,b,c],[A,B,C]);
 }
 const E=[];
 for(let a=1;a<=K;a++)for(let b=1;b<=K;b++)for(let A=1;A<=K;A++){
   const B=a+b-A;if(A!==a&&B>=1&&B<=K)E.push([a,b,A,B]);
 }
 for(let t=2;2*3**(t-1)<=K-1;t++)for(const [a,b,A,B] of E){
   if(a>A)continue;
   for(const [c,d,C,D] of E){
     if((C-c)%2!==0)continue;
     for(let s=t-2;s<=K*(t-2);s++){
       let R=s-(t-2);const mid=Array.from({length:t-2},()=>{const v=Math.min(K-1,R);R-=v;return v+1;});
       record(t,3n**BigInt(t)*(p(A)-p(a))+p(a+b+s)*(p(C)-p(c)),[a,b,...mid,c,d],[A,B,...mid,C,D]);
     }
   }
 }
 return M;
}
function witness(data,sign=1n){
 const pre=Array(data.depth-1).fill(1),W=[...pre,...data.w],V=[...pre,...data.v];
 function inv(z,steps){for(const a of [...steps].reverse()){const b=(z<<BigInt(a))-sign;if(b%3n!==0n)return 0n;z=b/3n;if(z<1n)return 0n;}return z;}
 for(let y=1n;y<100000n;y+=2n){const x=inv(y,W),z=inv(y,V);if(x%3n&&z%3n)return [String(y),String(x),String(z),W,V];}
 throw Error("witness not found");
}

const fixtures=[
 [3,[0]],[4,[1]],[5,[2]],[6,[2]],[7,[3,1]],
 [8,[3,2]],[9,[3,4]],[10,[3,4]],[11,[3,4]],[12,[3,4]]
];
for(const [K,depths] of fixtures){
  const rows=[...table(K).values()];
  if(String(rows.map(r=>r.depth))!==String(depths))throw Error("maxima");
  for(const d of rows)if(d.depth>0){witness(d,1n);witness(d,-1n);}
}
let n=0;
for(let a=1;a<=4;a++)for(let b=1;b<=4;b++)for(let c=1;c<=4;c++)
for(let A=a+1;A<=4;A++)for(let B=1;B<=4;B++){
 const C=a+b+c-A-B;if(C<1||C>4||a+b===A+B)continue;
 if((3n*(p(A)-p(a))+p(A+B)-p(a+b))%27n===0n){
   if(A!==a+1||b!==3||B!==4||C!==c-2)throw Error("template");n++;
 }
}
if(n!==6)throw Error("count");
```
