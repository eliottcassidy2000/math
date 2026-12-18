# The marked 0110 Collatz wall is exact through 100,000 steps

The [144/1,440 first-hit wall](./littlewood-collatz-144-1440-exact-first-hit-wall.md) compares the true even-arm orbit starting at A(s)=61118+531441s with the minimum m(s)=25339+196608s, for all integers s≥0. The first descent agrees with the first prefix violating 531441·3^o≥196608·2^j, where o is the prefix odd count. We extend this exact, all-parameter statement to **100,000** shortcut steps by bounding the additive error using the same prefix wall, not independent per-step multipliers.

## A sharp additive numerator bound at the first forbidden prefix

Write b_j for the least permitted odd count, and use b_0=0. It gains at most one per step. If a parity word first violates it at step j, b_j=b_(j−1)+1, the last step was even, and the final odd count is exactly k=b_(j−1). For each i from 1 to k, the i-th odd step must occur no later than the first index where b reaches i. Choosing precisely those indices always gives an allowed history through j−1.

The shortcut output is (3^k A(s)+C)/2^j, where C=∑_(i=1)^k 3^(k−i)·2^(t_i−1) for odd sites t_i. Moving each t_i to its latest allowed date simultaneously maximizes C. Thus on the last even step the maximum additive numerator is the C carried by the wall itself through j−1. To maintain this number, add an odd step only at a rise of b, updating C to 3C+2^(j−1). This is sharp over admissible parity words, though the maximizing word need not occur at the smallest tested parameter s.

On a permitted prefix, discard C≥0 for a lower bound, and test only odd count b_j. Both sign conditions become linear in s after clearing denominators. Through 100,000 the lower bound needs s≥1910 (maximal at step 50,492), while the latest-odd upper bound needs s≥4041 (maximal at step 75,219). The integer replay checks the starts s<4041 directly up to their first hit. All agree with the wall and the last of them first hits at step 129, at s=411. In particular the previous coefficient proof reaches s≥318 through 1,440, whereas the improved additive comparison keeps that same combined cutoff through 25,000.

## Exact survivor counts and the model's asymptotic rate

An odd affine slope makes s mod 2^j enumerate the j-bit parity words bijectively. The count is therefore the Pascal recursion killed below b. Normalize by 2^(j+3) to account for the original t=8s cut.
  
| j | b_j | Survivor density in original parameters | Numerator mod 10^9 |
|---:|---:|---:|---:|
| 144 | 90 | 2.035635e−5 | 521585068 |
| 1440 | 908 | 2.331594e−26 | 433687684 |
| 2880 | 1817 | 1.678288e−48 | 179562859 |
| 5760 | 3634 | 2.486770e−92 | 627287134 |
| 11520 | 7268 | 1.504452e−179 | 186425153 |

There is also an all-depth **word model** rate, separate from transfer to the actual orbit. For α=log(2)/log(3), the model's survivor fraction at depth j has logarithm −j D(α||1/2)+O(log j), where D=α log(2α)+(1−α)log(2(1−α)). The final barrier gives the binomial upper bound. For a lower bound take words with ceil(αj) odds; among the rotations of each word, starting after a minimum of the centered partial sums makes all prefixes lie at or above α times their length, hence above the weaker marked wall. At least a 1/j fraction of these words therefore survives. Stirling gives the stated exponential rate. This does not identify any actual survivor class after 100,000 and is not a proof of infinite descent.

## Integer replay

```js
const A=531441n,B=196608n,a=61118n,c=25339n;
const ceil=(x,y)=>x>0n?(x+y-1n)/y:x/y;
let p=1n,d=1n,C=0n,b=0,bar=[0],U=0n,L=0n,iU=0,iL=0;
for(let j=1;j<=100000;j++){
 const old=d;d*=2n;
 if(A*p<B*d){
  const u=ceil(a*p+C-c*d+1n,B*d-A*p);
  if(u>U){U=u;iU=j;}
  C=3n*C+old;p*=3n;b++;
 }
 if(A*p<B*d)throw Error("jump");
 bar[j]=b;
 const l=ceil(c*d-a*p,A*p-B*d);
 if(l>L){L=l;iL=j;}
 if(j===25000&&(L!==318n||U!==286n))throw Error("25k");
}
if(U!==4041n||iU!==75219||L!==1910n||iL!==50492)throw Error("bounds");
let last=0,wit=0;
for(let s=0n;s<4041n;s++){
 let x=a+A*s,k=0,j=0;
 for(j=1;j<=100000;j++){
  if(x%2n){x=(3n*x+1n)/2n;k++;}else x/=2n;
  const q=x<c+B*s;
  if(q!==(k<bar[j]))throw Error([s,j]);
  if(q){if(j>last){last=j;wit=s;}break;}
 }
 if(j>100000)throw Error("small start");
}
if(last!==129||wit!==411n)throw Error("last");
const residues=new Map([[144,521585068n],[1440,433687684n],[2880,179562859n],
 [5760,627287134n],[11520,186425153n]]);
let dp=[1n];
for(let j=1;j<=11520;j++){
 let f=bar[j],g=bar[j-1],next=Array(j-f+1);
 for(let k=f;k<=j;k++)next[k-f]=(dp[k-g]??0n)+(dp[k-g-1]??0n);
 dp=next;
 if(residues.has(j)&&dp.reduce((x,y)=>x+y,0n)%1000000000n!==residues.get(j))
  throw Error("count");
}
```
