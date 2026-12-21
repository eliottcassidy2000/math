# Five terminal vertices close every tested gap through r=10

Extend [Hadamard's four-invariant gluing law](https://github.com/eliottcassidy2000/math/blob/d8dce1e6ec9265d0e88d073e49526515b6b8dd52/research/hadamard-chan-pak-terminal-bank-four-invariants.md) from nontransitive terminal tournaments on four vertices to five. Require the nonempty proper marked set I of vertices pointing to the apex to be reachable from *every* terminal vertex. After stripping leading zero bits, the whole tournament is then strongly connected: the apex reaches the first chain vertex, the first chain vertex reaches the entire chain and terminal set, and every terminal vertex has a path back to the apex through I. Every chain vertex reaches the terminal set directly.

The four-statistic signature (h,g,C,D) retains exactly the count formula
```
H = g + 2hQ(b) + C B + D(B mod 2).
```
Here h and g count terminal Hamilton paths without and with the apex, and C,D are the sum and signed parity difference of terminal path weights, with each path ending in I weighted by the Hamilton count of its complement. Enumerating all labeled terminals gives 22 distinct reachable four-vertex signatures and **200** reachable five-vertex signatures, excluding transitive terminals and using only nonempty proper marks.

Using the complete one-apex test, the two triangle signatures, these 22 four-vertex signatures, and then the 200 five-vertex signatures gives:
```
r:                 5  6  7  8   9  10
before size five:  2  3  1  7  10  27
after size five:   0  0  0  0   0   0
```
These are misses in the open endpoint interval, not in all odd integers of comparable size. At r=10 one new witness is H=2,101,229, chain word 1000110100110100, terminal code 1014, I mask 29. Every newly repaired target has a strong witness; this does not assert strong witnesses for one-apex counts supplied without such a check, nor an upper bound of two on the feedback vertex number for the entire five-terminal bank.

## Exact signature routine

The code returns representatives in lexicographic edge-bit order (1 directs smaller to larger). For the census, apply the [complete one-apex chart](https://github.com/eliottcassidy2000/math/blob/521894a110ccb23a0da515ef348b7c907b387a1b/research/chan-pak-all-one-apex-width-gap-complete-census.md). For each signature enumerate reduced words with leading 1. As in Hadamard's proof, skip widths n if the lower bound g+C2^(n−1)+min(0,D) is at least the top of the gap; C is positive, so the same bound excludes every larger n. The upper bound g+(h+C)2^n+max(0,D) can skip small widths. In this calculation n≤2r+2 suffices for every listed signature, directly by the lower test at n=2r+3. Evaluate Q by summing ceil(prefix/2) before each zero. Include the triangle signatures (3,5,3,1) and (3,5,6,2).
```js
function bank(n){
let out=new Map();for(let m=0;m<1<<(n*(n-1)/2);m++){let E=Array(n+1).fill(0),k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++)if(m>>k&1)E[i]|=1<<j;else E[j]|=1<<i;
let F=(1<<n)-1, dp=Array.from({length:F+1},()=>new Int32Array(n)),hp=[1];for(let i=0;i<n;i++)dp[1<<i][i]=1;
for(let s=1;s<=F;s++){let h=0;for(let i=0;i<n;i++)if(dp[s][i]){h+=dp[s][i];for(let z=E[i]&~s;z;z&=z-1){let b=z&-z;dp[s|b][31-Math.clz32(b)]+=dp[s][i];}}hp[s]=h;}
if(hp[F]===1)continue;
for(let I=1;I<F;I++){let seen=I;for(let t=0;t<n;t++)for(let i=0;i<n;i++)if(E[i]&seen)seen|=1<<i;if(seen!==F)continue;
let C=0,D=0,g=0;for(let s=1;s<=F;s++){let h=0,ct=0;for(let x=s;x;x&=x-1){let b=x&-x;if(b&I)h+=dp[s][31-Math.clz32(b)];ct++;}h*=hp[F^s];C+=h;D+=ct&1?h:-h;}
E[n]=F^I;for(let i=0;i<n;i++)if(I>>i&1)E[i]|=1<<n;function f(v,s){if(!s){g++;return;}for(let z=E[v]&s;z;z&=z-1){let b=z&-z;f(31-Math.clz32(b),s^b);}}for(let i=0;i<=n;i++)f(i,((1<<(n+1))-1)^(1<<i));out.set([hp[F],g,C,D].join(),[hp[F],g,C,D,m,I]);
for(let i=0;i<n;i++)E[i]&=F;
}}
return [...out.values()];}
if(bank(4).length!==22||bank(5).length!==200)throw Error('bank size');
```

The coverage is finite through r=10. The bank construction is distinct from internal short reversal, which changes an edge inside the chain.
