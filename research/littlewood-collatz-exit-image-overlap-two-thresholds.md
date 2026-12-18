# Collatz exit debit survives the overlap with one-halving images

Combine [Weil's exit-source charge](https://github.com/eliottcassidy2000/math/blob/ddc6c40bd92f9f167c0f2f351eb25d2c80c09497/research/weil-collatz-suffix-width-with-exit-debit.md) with the [one-halving image-height discount](https://github.com/eliottcassidy2000/math/blob/bd3b06bb66208cf6af286370466c8a84ca315a65/research/littlewood-collatz-suffix-and-image-height-combined-447.md). The charges cannot simply be added on the same source. Instead an overlapping charge moves to the successor. The exact replay forces **44,917,858,023,033** high odd sites for each of Banthia's 447 listed periods, 1,031,052,478 above the previous common minimum. This is still a shape restriction.

Let m>1 be the cycle minimum, k odd sites, h total halvings, s sites at least 2m, and e exits from [m,2m). Put B=max(0,2k−h) and D=h log 2−k log 3. At least B odd sites are one-halving images and thus above 3m/2. The previous argument discounted the subset of these inside the first band, of cardinality at least max(0,B−s), alongside the s outside sites. Consider an exit source x.

* If x is not a one-halving image, the old estimate paid its full 1/m. Since its exit must use one halving, x≥(4m−1)/3≥7m/6, so this payment can be reduced by at least 1/(7m).
* If x is a one-halving image, its outgoing step goes to y>9m/4. The old estimate paid 1/(2m) for y; reduce it by 1/(18m).

The newly charged in-band sources are distinct, and the charged outside targets are distinct by cycle injectivity. Therefore

    3mD < k−s/2−max(0,B−s)/3−e/18.

For each s<k/8 use n=k−s−1 and p=3e+1, so p<n throughout the replay. The lower cost F(p) balances n gaps over p chains with the suffix cost W(t) of the preceding note. Increasing e splits at least one chain of length t≥2. Split a longest chain into lengths 1 and t−1, then optimize. Since W(1)=2, W(2)=10 and W(t)≥3W(t−1)+2, this saves at least W(t)/2≥F(p)/(2p). Further splits help. The right-hand budget falls by only 1/18 out of at least k/2−s/18. It follows that the ratio of the lower cost to the upper budget is smallest at e=s, so testing e=s is a valid relaxation, not an assumption about actual exits. In the relaxed test increasing s also discards one gap, saving at least F/n before adding extra chains. The upper budget falls by at most 5/9 out of at least k/2−s/18 (in fact it is at least k−k/3−s/2−s/18> (1/2+1/18)k for s≤k/8). Thus the test is monotone. Cases s≥k/8 are already above the computed lower quotas.

Replay with [the CSV](https://github.com/anotb/collatz-density/blob/main/cycles/lengths.csv). Mode 0 reports the unweighted suffix-width baseline; mode 1 reports the combined test.

```js
const replay = (csv) => {

const S=10n**65n;
function l(d){let lo=0n;for(let j=0n;j<70n;j++)lo+=2n*S/((2n*j+1n)*d**(2n*j+1n));const b=141n*d**139n*(d*d-1n);return [lo,lo+70n+(2n*S+b-1n)/b];}
const [lo2]=l(3n),[,hi3]=l(2n);
let rs=[]; const W=[0n]; for(let i=0;i<=200;i++){const a=3n**BigInt(i);W.push(3n*W.at(-1)+2n*(1n<<BigInt(a.toString(2).length-1)));}
for(const row of csv.trim().split(/\r?\n/).slice(1)){
  const [N,k,h]=row.split(",").map(BigInt),D=h*lo2-k*hi3;
  const B=2n*k-h;
  if(N>200000000000000000n)continue;
  if(D<=0n||3n**199n*3n*D<k*S)throw Error('precision');
  const solve=(mode)=>{
    let a=0n,b=k/8n;
    function ok(s){const n=k-s-1n;if(!n)return true;const P=3n*s+1n,p=P<n?P:n,q=n/p,r=n%p;if(q>200n)return false;
    const F=(p-r)*W[Number(q)]+r*W[Number(q+1n)];
    const budget=6n*k-(mode?3n*s+2n*(B>s?B-s:0n):0n);
    return 54n*D*F<(3n*budget-(mode? s:0n))*S;}
    while(a<b){const m=(a+b)>>1n;if(ok(m))b=m;else a=m+1n;}
    if(a>0n&&ok(a-1n)||!ok(a))throw Error('boundary');
    return a;
  };
  rs.push([N,solve(0),solve(1)]);
}
const minima=[1,2].map(i=>rs.reduce((a,b)=>a[i]<b[i]?a:b));
const diffs=rs.map(x=>x[2]-x[1]);
return [rs.length,minima,rs.slice(0,4),diffs.reduce((a,b)=>a<b?a:b),diffs.reduce((a,b)=>a>b?a:b)];
};
console.log(JSON.stringify(replay(csv), (_,x) =>
  typeof x === "bigint" ? x.toString() : x));
```
