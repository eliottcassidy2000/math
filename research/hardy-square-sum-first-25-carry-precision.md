# Sharp Pascal carry precision through the first 25 square-sum graphs

The [Farey/Rule 90 atlas](https://github.com/eliottcassidy2000/numerology/blob/ad625185ee630bee58e992165cc0922357c1e8d2/atlases/first-25-farey-parents-square-sums-rule90.md) tests parity; the [forced-seam census](https://github.com/eliottcassidy2000/math/blob/ec3217ae2898e935b070f4846ea63ecf3fc72e9e/research/first-25-square-sum-seam-and-beatty-degree-threshold.md) identifies its lost edge 7–18. How much of Pascal's triangle actually has to be retained?

For positive x,y put c(x,y)=v₂(binomial(x+y,x)). From v₂(n!)=n−popcount(n), c is popcount(x)+popcount(y)−popcount(x+y), exactly the number of binary carry-outs when adding x and y. Keeping the Pascal coefficient nonzero mod 2^j is equivalent to c<j.

**Raw endpoints:** Q25 has no Hamilton path mod 32 and all ten mod 64. At precision 32, 18, 21 and 23 are leaves, with only neighbors 7, 4 and 2. Both 15–21 and 13–23 have five carries, while 7–18 only has two. Three leaves forbid a spanning path. At most five carry-outs are possible for x+y≤49.

**Keep the gcd as a scale mark, then count on divided endpoints:** For d=gcd(x,y), use c(x/d,y/d). The edge 15–21 now reads 5+7, lowering its carry count from five to three. Exactly one path survives mod 32, none survives mod 16, and all ten survive mod 64. The unique surviving path uses 3–13 instead of 23–13:
`18–7–9–16–20–5–11–25–24–1–8–17–19–6–10–15–21–4–12–13–3–22–14–2–23`.
The scale must remain marked: throwing out noncoprime edges cannot recover any path at Q25.

Distributions by (worst edge carry count):(total carry count) through 25; reversal counted once:
- Q1: raw `{"0:0":1}`; normalized `{"0:0":1}`.
- Q15: raw `{"4:37":1}`; normalized `{"4:33":1}`.
- Q16: raw `{"4:37":1}`; normalized `{"4:33":1}`.
- Q17: raw `{"4:37":1}`; normalized `{"4:33":1}`.
- Q23: raw `{"5:51":1,"5:49":1,"5:50":1}`; normalized `{"5:46":1,"5:44":1,"5:45":1}`.
- Q25: raw `{"5:54":4,"5:55":1,"5:57":3,"5:52":1,"5:59":1}`; normalized `{"5:47":3,"5:50":3,"5:52":2,"5:45":1,"4:49":1}`.

The least raw total at Q25 is 52. The least normalized total is 45, but the only path minimizing its worst normalized edge has total 49. So the local precision and aggregate repair budget provably make different choices. Compare the [Collatz timed carry/frieze distinction](https://github.com/eliottcassidy2000/math/blob/f59a7549b08467551bab01b099de3c546d04d1f9/05-knowledge/results/frieze_collatz_reset2_20261007.md): a compressed read does not tell us which path satisfies named checks. No general Hamiltonicity or Collatz claim follows.

## Reproduction (JavaScript)

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function wt(a,b){
 let z=1n;for(let j=1;j<=a;j++) z=z*BigInt(b+j)/BigInt(j);
 let v=0;for(;z%2n===0n;z/=2n) ++v;
 let c=0,w=0;for(let x=a,y=b;x||y||c;x>>=1,y>>=1){
   c=((x&1)+(y&1)+c)>=2?1:0;w+=c;
 }
 if(w!==v) throw Error('valuation mismatch');return v;
}
for(let n=1;n<=25;n++){
 const G=Array.from({length:n+1},()=>[]);
 for(let a=1;a<=n;a++)for(let r=2;r*r<2*n;r++){
   const b=r*r-a;if(b<=a||b>n)continue;
   const d=gcd(a,b),w=wt(a,b),u=wt(a/d,b/d);
   G[a].push([b,w,u]);G[b].push([a,w,u]);
 }
 const hist={},reduced={};
 for(let s=1;s<=n;s++)visit(s,s,1<<(s-1),1,0,0,0,0);
 function visit(s,x,seen,h,m,t,u,v){
   if(h===n){
     if(n===1||s<x)for(const [H,k] of [[hist,m+':'+t],[reduced,u+':'+v]])H[k]=(H[k]||0)+1;
     return;
   }
   for(const [y,a,b] of G[x])if(!(seen&(1<<(y-1))))
     visit(s,y,seen|(1<<(y-1)),h+1,Math.max(m,a),t+a,Math.max(u,b),v+b);
 }
 if(Object.keys(hist).length)console.log(n,hist,reduced);
}
```
