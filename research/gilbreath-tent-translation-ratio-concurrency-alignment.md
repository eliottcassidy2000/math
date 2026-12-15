# Translation-ratio alignment of tent concurrency profiles

The [mixed singular-series calculation](https://github.com/eliottcassidy2000/math/blob/57aaae3f4326d9bcf89df6c214407f0d9194f131/research/gilbreath-tent-mixed-singular-series-concurrency.md) at common translation 1 has an exact tunable version. Let d_A(x) denote the positive deficit at rational address −x for template A with unit translation. For positive integer translations m_A,m_B its mixed coefficient is
```
C_AB(m_B/m_A) = Σ_(x/y=m_B/m_A) d_A(x) d_B(y).
```
The reason is that all addresses are multiplied by their respective translations, so they meet exactly when m_A x=m_B y. The marginal totals D_A,D_B stay unchanged. This is a multiplicative cross-correlation of whole concurrency addresses, not a histogram of collision multiplicities. Group all pairs by their reduced ratio, and the complete finite ledger has total mass D_A D_B.

## Pair and joint optima

For the same five archived template rows, all pair maxima are unique in the ratio m_B/m_A:

| Words A,B | Coefficient at equal translations | Maximum | Ratio |
|--|--:|--:|--:|
| 87,155 | 168 | 168 | 1 |
| 87,1639 | 146 | 182 | 3/2 |
| 87,9558 | 224 | 224 | 1 |
| 87,12700 | 148 | 200 | 2 |
| 155,1639 | 78 | 135 | 3 |
| 155,9558 | 210 | 210 | 1 |
| 155,12700 | 120 | 200 | 2 |
| 1639,9558 | 130 | 226 | 1/2 |
| 1639,12700 | 276 | 276 | 1 |
| 9558,12700 | 172 | 284 | 2 |

For 1639,9558,12700 all three maxima coexist, at translations (2,1,2); the sum is 786. For 87,155,1639 the individual ratios cannot coexist, since 1 times 3 is not 3/2. The exact joint maximum is 476 instead of the sum of pair maxima 485, attained only up to common scaling by (2,2,3). At equal translations its sum is 392. To certify the joint optimum, consider the three choices of two-edge spanning tree: choose the two supported positive ratios, which force the third. A disconnected support has at most one nonzero term and cannot beat the displayed witness. This is a concrete gluing obstruction: individual best comparisons do not necessarily have a common marked carrier.

If both translations range from 1 to H, an eligible reduced ratio a/b is realized by precisely floor(H/max(a,b)) pairs, and each pair has just one ratio. Positive overlap therefore has density O(1/H) in that square, with the exact coefficient sum_(a/b supported) 1/max(a,b) and an O(1/H²) error for fixed templates. For every ratio outside the finite ledger and with both D positive, the generic local covariance numerator is strictly negative, −D_A D_B/q⁴. This is a pointwise statement for primes outside the exceptions of that ratio, not a uniform statement in q or a claim about the full Euler product or the frequency of prime packets.

## Exact replay

```js
const {out,ledgers}=(()=>{const rows={87:[0,0,1,3,6,2,7,2,6,3,1,0,0],155:[0,0,1,3,0,4,9,4,0,3,1,0,0],9558:[1,1,0,2,5,1,6,0,7,0,6,1,5,2,0,1,1],1639:[3,3,4,6,9,5,0,6,13,6,0,5,9,6,4,3,3],12700:[4,4,3,1,4,8,13,7,0,7,13,8,4,1,3,4,4]};
const gcd=(a,b)=>b?gcd(b,a%b):a,frac=(a,b)=>{const d=gcd(a,b);return a/d+"/"+b/d;};
const D={};for(const [w,Z] of Object.entries(rows)){const B=[0];for(const x of Z)B.push(B.at(-1)+x);const addr=new Set();
for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++)if(B[j]!==B[i])addr.add(frac(j-i,B[j]-B[i]));
D[w]=Array.from(addr,s=>{const [a,b]=s.split("/").map(Number);return [a,b,B.length-new Set(B.map((u,i)=>b*i-a*u)).size];});}
const out=[];const ledgers={};const words=[87,155,1639,9558,12700];
for(let i=0;i<words.length;i++)for(let j=i+1;j<words.length;j++){const A=words[i],B=words[j],V=new Map();
 for(const [a,b,h] of D[A])for(const [c,d,k] of D[B]){const s=frac(a*d,b*c);V.set(s,(V.get(s)??0)+h*k);}
 ledgers[A+','+B]=Array.from(V);const peak=Math.max(...V.values());out.push({A,B,ratioCount:V.size,base:V.get("1/1"),peak,at:[...V].filter(([,v])=>v===peak).map(([s])=>s),mass:[...V.values()].reduce((s,v)=>s+v,0)});
}return {out,ledgers};})();
const M=Object.fromEntries(Object.entries(ledgers).map(([k,v])=>[k,new Map(v)]));
const gcd=(a,b)=>b?gcd(b,a%b):a,xy=s=>s.split("/").map(Number);
function times(r,s,divide){
 const [a,b]=xy(r),[c,d]=xy(s);
 let x=a*(divide?d:c),y=b*(divide?c:d);
 const g=gcd(x,y);return x/g+"/"+y/g;
}
const A=M["87,155"],B=M["87,1639"],C=M["155,1639"];
let max=0,winners=new Set();
function update(r,s,t){
 const v=(A.get(r)??0)+(B.get(s)??0)+(C.get(t)??0);
 if(v>max){max=v;winners.clear();}
 if(v===max)winners.add([r,s,t].join(","));
}
for(const r of A.keys())for(const s of B.keys())update(r,s,times(s,r,true));
for(const r of A.keys())for(const t of C.keys())update(r,times(r,t,false),t);
for(const s of B.keys())for(const t of C.keys())update(times(s,t,true),s,t);
if(max!==476||winners.size!==1||!winners.has("1/1,3/2,3/2"))throw Error("joint");
console.log(out,max,[...winners]);
```
