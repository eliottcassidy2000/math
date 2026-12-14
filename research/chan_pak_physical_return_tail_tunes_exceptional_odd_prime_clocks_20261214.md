# Exceptional odd clocks can be tuned by a physical tournament tail

The [original marked strong-tournament trade](https://github.com/eliottcassidy2000/math/blob/fbdc82fb6d2e6e8f1d9cae055e3dc1607d4216fa/research/ramanujan_chan_pak_strong_tournament_path_parity_trade.md) has one exceptional odd clock at 17 by [Shannon's calculation](https://github.com/eliottcassidy2000/math/blob/eea54c5da1eda75af5ce5ad770df7edb581b4794/research/strong_tournament_path_parity_trade_exact_odd_clock_seventeen_exception_20261214.md). Here the weights of the two channels are changed by adding actual vertices, keeping the original intrinsic ascent statistic, not by changing the weight assigned to a return on paper. The viewpoint comes from the [atlas extension ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/extension-ledger-and-arithmetic-guard-separators.md): retain both response channels until the physical closure.

## The tail interface

Start with s, the d five-vertex switch blocks, a fixed tail V, and a terminal t in ordinal order. Reverse only s→t. Assume V is an ordinal chain of regular tournaments, including singleton blocks. Then within each tail component global scores are equal, and between them they decrease. The score at t is one, so even a final singleton followed by t adds no ascent. The only outside-core ascent is t→s. The core block score intervals remain disjoint, strictly above every tail score and below the unique top s. Hence the original A/B classification still gives 2^d nonisomorphic strong tournaments. For strong connectivity every vertex other than t can reach t (directly except s), and t reaches s, which reaches all others.

Let A be the number of Hamilton paths in V, and B the number of ordered two-path covers on complementary subsets of V, with empty subsets allowed. In the no-return case V is traversed in one path, followed by t. In the return case the initial portion uses t to end the first path of the tail cover and then crosses t→s; it is the only vertex required in that portion of the tail, and the other path of V may be empty. If all core vertices precede the return, s still has forward arcs to *every* remaining tail vertex. So there is no forbidden empty-core suffix. Both channel factors are exactly A,B with no polynomial ascent terms supplied by V. In particular the even-minus-odd histogram is
```
 Δ=(1−X)^d [ A(4X)^d + B X(6(2+3X))^d ].
```
The ordinary count of every switch word remains A·9^d+B·84^d. Ordinal appending r singleton vertices to V preserves A and multiplies B by 2^r.

## Exact odd-clock rule

At p≥7 with p not dividing AB, set δ=B/A and ρ=2/15 in F_p. Rational Taylor division of the bracket at X=1 by the return channel's unit reduces to 1+δ^(-1)R(X), where R(1)=ρ^d and R'(1)/R(1)=(2d−5)/5. On stationarity the second logarithmic derivative is −3/5, a unit. At ζ_p in the augmentation lattice the valuation of the bracket is therefore 0, 1, or 2: it is positive iff ρ^d=−δ and it is 2 exactly when also 2d=5 mod p. The common content exponent is floor((d−1+v)/(p−1)), as in the original 17-clock result. Thus one extra digit occurs exactly in one of the following:
```
 d≡0 mod p−1,   δ=−1 mod p;
 d≡−1 mod p−1,  δ=−15/2 mod p,  2d=5 mod p.
```
There is no extra digit elsewhere among unit odd clocks. The untouched 3- and 5-clocks have baseline content for a transitive tail, since the non-return channel is a unit while the return channel vanishes in the residue field.

## Tunability and the sevenfold example

For r singleton tail vertices A=1 and B=2^r. The full exceptional odd-prime palette is now exactly the p≥7 dividing (2^r+1)(2^(r+1)+15); the depth progressions are in the rule above. At r=0 it reduces to 17 at d≡79 mod 272. At r=1 it is instead **19**, with d≡107 mod 342. Using r=2^j, j≥2, gives infinitely many possible exceptional primes as the physical tail varies: the numbers 2^(2^j)+1 are pairwise coprime and all have a prime factor greater than 5. In contrast, no purely transitive tail selects 7 because powers of 2 modulo 7 never equal −1 or −15/2.

To reach 7 take the regular circulant tournament on Z/9 with forward steps {1,2,3,5}. Exact ordered subset-path census gives A=3357 and B=50004. The ratio modulo 7 is −1. Thus **the 7-clock gains exactly one digit at depths divisible by six**. Append two singleton tail vertices and the ratio becomes 3=−15/2 mod 7. The gain now occurs exactly at **d≡41 mod 42**. In either case the ordinary totals retain their 3-divisibility; this is not a construction of all counts p or 7p. It shows a physically realizable switch of the exceptional clock for one intrinsically marked Hamilton-path statistic. It is neither a Chan–Pak proof nor an absolute-shtuka construction.

## Exact replay

The subset DP checks the nontransitive tail weights. The circular convolution checks the valuation formula on eleven odd clocks, six transitive tail lengths, and d up to 125, and checks both 7-progressions through d=100.

~~~js
function stats(n,rows){
 const N=1<<n,M=N-1;
 const dp=Array.from({length:N},()=>Array(n).fill(0n));
 for(let i=0;i<n;i++)dp[1<<i][i]=1n;
 for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(dp[s][i])for(let u=rows[i]&~s;u;u&=u-1){let b=u&-u,j=31-Math.clz32(b);dp[s|b][j]+=dp[s][i];}
 let H=dp.map(a=>a.reduce((q,s)=>q+s,0n));H[0]=1n;
 return [H[M],H.reduce((a,x,i)=>a+x*H[M^i],0n)];
}
const cyc=(n,ds)=>Array.from({length:n},(_,i)=>ds.reduce((r,d)=>r|(1<<((i+d)%n)),0));
if(String(stats(9,cyc(9,[1,2,3,5])))!=="3357,50004")throw Error('tail census');
const v=(n,p)=>{let z=0;while(n&&n%p===0n){n/=p;z++;}return n?z:Infinity;};
function check(p,d,A,B){
 const P=BigInt(p),e0=Math.floor((d-1)/(p-1)),M=P**BigInt(e0+3),z=()=>Array(p).fill(0n);
 const mul=(a,b)=>{const w=z();for(let i=0;i<p;i++)for(let j=0;j<p;j++)w[(i+j)%p]=(w[(i+j)%p]+a[i]*b[j])%M;return w;};
 const pow=(a,k)=>{let s=z();s[0]=1n;for(;k;k>>=1,a=mul(a,a))if(k&1)s=mul(s,a);return s;};
 const f=z(),g=z(),h=z();f[0]=1n;f[1]=-1n;g[1]=4n;h[0]=12n;h[1]=18n;
 const gg=pow(g,d),hh=pow(h,d),r=mul(pow(f,d),gg.map((x,i)=>BigInt(A)*x+BigInt(B)*hh[(i+p-1)%p]));
 return Math.min(...r.map(x=>v(x,P)));
}
for(const p of [3,5,7,11,13,17,19,23,31,47,79])for(let t=0;t<=5;t++)for(let d=1;d<=125;d++){
 const e=Math.floor((d-1)/(p-1))+(p>=7&&((d%(p-1)===0&&(2**t+1)%p===0)||(d%(p-1)===p-2&&(2**(t+1)+15)%p===0&&(2*d-5)%p===0))?1:0);
 if(check(p,d,1,2**t)!==e)throw Error([p,t,d,e]);
}
for(let d=1;d<=100;d++){
 const e=Math.floor((d-1)/6);
 if(check(7,d,3357,50004)!==e+Number(d%6===0))throw Error("seven zero class "+d);
 if(check(7,d,3357,4*50004)!==e+Number(d%42===41))throw Error("seven minus one class "+d);
}

~~~
