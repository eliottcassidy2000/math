# At the 1440 clock, allow every inverse exponent and price the excursion

In the [joint dyadic–ternary fence](./collatz-0110-joint-dyadic-ternary-1440-density-fence.md), the reverse gate was capped below 16m/3, so its alphabet was {1,2,3}. Dropping that alphabet restriction gives a complementary bound. In this named least-gap chart, outside a fraction **<5·10^−46** of parameter classes, the two 1440-step probes force either a forward descent or a backwards excursion reaching **2^45 times the minimum** (or the absence of a viable backward history). This is a residue-class bound, not a claim about every t or every cycle.

## Arbitrary positive exponents, finite prefix counts

Let y_0=m and traverse an alleged odd cycle backwards. At each inverse step, 2^a_i y_(i−1)=3y_i+1, with a_i any positive integer. Put A_j=sum_(i≤j) a_i. If every backwards site through step k lies in [m,Cm), then

    3^j ≤ 2^A_j < C (3+1/25339)^j

for each j≤k. There is no upper bound on the alphabet imposed by hand. The inequality follows from the same telescoping product as before and prices all +1 terms at the fixed marked lower height. The lower and upper allowed endpoints are integers computed by powers; call them l_j and h_j. The exact overcount of admissible words has recurrence

    D_j(S) = 1_(l_j≤S≤h_j) · sum_(R<S) D_(j−1)(R).

The running sum uses the sole fact that a_j=S−R is a positive integer; there is no need to enumerate words over an infinite alphabet. A length-k word still fixes at most one residue of s mod 3^(k−1). Multiplying that address count by the independent binary address count of the *same* s is exact CRT counting. Any actual correlations of carries can only remove classes.

Take C=2^floor(k/32): one bit of allowed growth per 32 reverse moves. This makes the 1440 clock 32·45 an explicit height budget. At k=1440 the final summed exponent must lie in [2283,2327]. The two results are:

| k | allowed ratio C | upper bound on remaining t classes |
|---:|---:|---:|
|144|16|1.18·10^−18|
|1440|2^45|5·10^−46|

Thus the old narrow height-window experiment and the new large-excursion experiment trade different quantities: an improvement in the size of the forbidden interval costs residue exclusions, but it does not require truncating the possible halving words.

## Integer replay

Take gate from [the dyadic first-hit test](./collatz-0110-twin-reflection-144-1440-prefix-descent-density.md).

```js
function tall(k){
 const C=1n<<BigInt(Math.floor(k/32)); let Q=1n,P=1n,R=1n, lo=0,hi=0,l2=1n,h2=1n, n=[1n];
 for(let j=1;j<=k;j++){
   const prev=lo;Q*=25339n;P*=76018n;R*=3n;
   while(l2<R){lo++;l2*=2n;}
   while(2n*h2*Q<C*P){hi++;h2*=2n;}
   let ptr=prev,c=0n;const out=[];
   for(let s=lo;s<=hi;s++){while(ptr<s&&ptr-prev<n.length){c+=n[ptr-prev];ptr++;}out.push(c);}
   n=out;
 }
 return {lo,hi,n:n.reduce((a,b)=>a+b,0n).toString(),d:(3n**BigInt(k-1)).toString()};
}
const f=gate(1440);
for(const [k,num,exp] of [[144,118n,20n],[1440,5n,46n]]){
 const r=tall(k),n=BigInt(r.n)*BigInt(f[k].n),d=BigInt(r.d)*BigInt(f[k].d);
 if(n*10n**exp>=num*d)throw Error("height density at "+k);
 if(k===1440&&(r.lo!==2283||r.hi!==2327))throw Error("1440 terminal corridor");
}
```
