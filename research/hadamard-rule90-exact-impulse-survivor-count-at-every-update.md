# Exact Rule 90 impulse survivor counts at every update

The [sharp identification horizon](https://github.com/eliottcassidy2000/math/blob/62e9feff778ff9e2d835f01864c04019c13d9e6a/research/hadamard-rule90-sharp-impulse-rule-identification-horizon.md) is the last birth. The same marked four-chart calculation gives the entire birth census. Let F(n,T) be the number of n-bit factors visible in the zero-padded binary Pascal rows 0 through T. Then F(n,0)=n+1 and F(1,T)=2. For n≥2, T≥1, write m=floor(n/2), a=ceil(n/2), b=m+1, u=floor(T/2), v=floor((T−1)/2). The exact recurrence is
```
F(n,T) = F(m,u)+F(a,u)+F(a,v)+F(b,v)
       − 5 − [ v ≥ next_power_of_two_at_least(b)−1 ].
```
The first two terms are the two zero-insertion charts from even times; their intersection is the all-zero word. The last two are the duplication charts from odd times; their intersection is zero, plus all-one exactly when the larger parent width b can be solid. The intersection of the two chart unions is exactly zero and the two endpoint singletons; these three words are present already in rows 0 and 1. The constant-zero correction is thus one plus one plus three. Inside each chart the code is injective.

For a radius-r binary rule, r≥1, agreement with the Rule 90 impulse through update U≥1 fixes exactly F(r,U−1)+F(r+1,U−1)−1 truth-table entries. The remaining choices are independent. The base-2 log of the survivor count is the truth-table size 2^(2r+1) minus that many entries. First-disagreement counts at each update are successive differences of the survivor counts. This counts alternatives on identical public snapshots only, not a stationary-center identification result.

```js
function count(n,t,memo=new Map()){
if(t===0)return n+1;if(n===1)return 2;const key=n+":"+t;
if(memo.has(key))return memo.get(key);
const u=Math.floor(t/2),v=Math.floor((t-1)/2),m=Math.floor(n/2),a=n-m,b=m+1;
const r=count(m,u,memo)+count(a,u,memo)+count(a,v,memo)+count(b,v,memo)-5-Number(v>=2**Math.ceil(Math.log2(b))-1);
memo.set(key,r);return r;
}
const S=Array.from({length:33},()=>new Set()), M=new Map();let p=1n,N=0;
for(let t=0;t<128;t++){
 for(let n=1;n<=32;n++){
  let w=p<<BigInt(n),mask=(1n<<BigInt(n))-1n;
  for(let j=0;j<t+2*n;j++,w>>=1n)S[n].add(w&mask);
  if(S[n].size!==count(n,t,M))throw Error([n,t]);
  N++;
 }
 p^=p<<1n;
}
if(N!==4096)throw Error("replay size");
```
