# The divisor test and complete repeated Gaussian joint spectrum through width 23

Euler's smaller-tied-period observation removes an unnecessary second candidate. There is a further simplification: **the forced period m passes exactly when every nontrivial divisor of m occurs in the cyclotomic support.** Together with the smooth-neighbor reduction this gives the complete fixed-width catalogue below, for every repeat R>=2, with no numerical height cutoff.

Let S be the indices of the squarefree cyclotomic support of [a choose b]_q. Let h_p be the length of the initial run p,p^2,... contained in S, and put m=product p^h_p. On the identity chain this is the smallest attaining primewise depth by Gauss's step formula, including at the exceptional binary tie. Every nonidentity zero-cost test is preserved under taking a divisor of the period: this deletes tame indices and decreases the required initial segments in the surviving indices. Thus if any period attains all lower bounds, m does.

If m passes and d>1 divides m, induct on the number of distinct primes dividing d. Pure prime powers are present by definition of m. For mixed d=p^e u with u>1 and p not dividing u, induction gives u in S. The tame u sector is active at p and must have zero cost, so p^e u is in S. Conversely if every such divisor is present, every tame u>1 under the period already has all its required lower levels. This proves the test. For a Gaussian coefficient it suffices to test m itself (if >1) and its divisors up to b: if m is selected then it divides some entry of a-b+1,...,a; every divisor above b persists because no denominator factor can remove it.

Two primes >b in separate entries of the numerator would both be forced in m, but their product cannot divide any entry (each large prime has only one multiple there). Therefore all primes >b belong to at most one exceptional entry. If b>=4 there are two remaining consecutive b-smooth integers. If b=3 the only potentially problematic layout would place the exceptional entry at the middle; the two remaining entries differ by two and are separately 3-smooth. For the width-three table below, instead of needing that layout analysis, use symmetry [a choose 3]=[a choose a-3] for a<=5, and Euler's elementary width-three classification (or apply Lehmer's consecutive and gap-two tests to these layouts). The Pell replay below additionally checks the middle exception at width three.

Use [Lehmer, On a problem of Størmer, Theorems 1 and 2](https://doi.org/10.1215/ijm/1256067456). For gap one, scan the first max(3,(p_max+1)/2) Pell powers for D=2Δ, Δ a squarefree product of allowed primes, skipping D=4; retain x odd and y even and smooth, and set n=(x-1)/2. For gap two, scan the same range for squarefree D>1 and smooth y, and set n=x-1. These are exhaustive by Lehmer. A smooth pair n,n+1 can occur in the numerator for a=n+j with 1<=j<b; the additional gap-two candidate for b=3 is a=n+2. Reject unless at most one entry is nonsmooth, then apply the divisor test.

## Exact output

Entries a:m show the upper index and least jointly attaining period. The pair and candidate counts below are for the consecutive-pair pass; the gap-two audit at width three returns the same final spectrum.

| b | smooth pairs | candidate windows | a:m |
|---:|---:|---:|:---|
| 3 | 4 | 5 | 3:1, 4:4, 5:5, 9:7 |
| 4 | 4 | 4 | 4:1, 5:5 |
| 5 | 10 | 7 | 5:1, 6:6 |
| 6 | 10 | 5 | 6:1, 7:7, 8:7, 9:7 |
| 7 | 23 | 6 | 7:1, 8:8, 9:9 |
| 8 | 23 | 5 | 8:1, 9:9 |
| 9 | 23 | 4 | 9:1, 10:10 |
| 10 | 23 | 3 | 10:1, 11:11 |
| 11 | 40 | 6 | 11:1, 12:12 |
| 12 | 40 | 5 | 12:1, 13:13 |
| 13 | 68 | 6 | 13:1, 14:14 |
| 14 | 68 | 5 | 14:1, 15:15, 16:15 |
| 15 | 68 | 4 | 15:1, 16:16, 17:17 |
| 16 | 68 | 3 | 16:1, 17:17 |
| 17 | 108 | 6 | 17:1, 18:18 |
| 18 | 108 | 5 | 18:1, 19:19 |
| 19 | 167 | 10 | 19:1, 20:20 |
| 20 | 167 | 9 | 20:1, 21:21 |
| 21 | 167 | 8 | 21:1, 22:22 |
| 22 | 167 | 7 | 22:1, 23:23 |
| 23 | 241 | 8 | 23:1, 24:24 |

Beyond the two trivial values a=b and a=b+1, the surviving pairs (b,a) through width 23 are (3,5),(3,9),(6,8),(6,9),(7,9),(14,16),(15,17).

## Replay (JavaScript)

~~~js
const primes=[2n,3n,5n,7n,11n,13n,17n,19n,23n];
function sqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
function pell(D){
 let s=sqrt(D),m=0n,d=1n,a=s,h=1n,H=0n,k=0n,K=1n;
 if(s*s===D)return null;
 for(;;){[h,H]=[a*h+H,h];[k,K]=[a*k+K,k];if(h*h-D*k*k===1n)return [h,k];m=d*a-m;d=(D-m*m)/d;a=(s+m)/d;}
}
function smooth(v,P){for(const p of P)while(v%p===0n)v/=p;return v===1n;}
for(let b=3;b<=23;b++){
 let P=primes.filter(p=>p<=b),cs=new Set,limit=Math.max(3,(Number(P.at(-1))+1)/2);
 for(let gap=1;gap<=(b===3?2:1);gap++)for(let mask=0;mask<(1<<P.length);mask++){
  let D=gap===1?2n:1n; P.forEach((p,i)=>{if(mask>>i&1)D*=p;});
  let F=pell(D);if(!F)continue;
  let [X,Y]=F,x=1n,y=0n;
  for(let j=0;j<limit;j++){[x,y]=[X*x+D*Y*y,X*y+Y*x];
   if(!smooth(y,P)||(gap===1&&(x%2n!==1n||y%2n!==0n)))continue;
   let n=Number(gap===1?(x-1n)/2n:x-1n);
   for(let i=gap;i<b;i++){let a=n+i;if(a<b)continue;
    let rough=0;for(let k=0;k<b;k++)if(!smooth(BigInt(a-k),P))rough++;
    if(rough<=1)cs.add(a);
   }
  }
 }
 let out=[];
 for(let a of cs){
  let carry=d=>Math.floor(a/d)-Math.floor(b/d)-Math.floor((a-b)/d)===1, f=new Set,m=1n;
  for(let j=0;j<b;j++){let x=a-j;for(let p=2;p*p<=x;p++)if(x%p===0){f.add(p);while(x%p===0)x/=p;}if(x>1)f.add(x);}
  for(let p of f)for(let d=p;d<=a&&carry(d);d*=p)m*=BigInt(p);
  if(m>BigInt(a)||(m>1n&&!carry(Number(m))))continue;
  let ok=true;for(let d=2;d<=b;d++)if(m%BigInt(d)===0n&&!carry(d))ok=false;
  if(ok)out.push([a,Number(m)]);
 }
 console.log(b,out.sort((x,y)=>x[0]-y[0]));
}
~~~
