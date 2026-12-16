# The two-phase common-hole test under arbitrary dilation

The [sign-reversal census](https://github.com/eliottcassidy2000/math/blob/b0aa7c63ccf5c5886e2d9913c708498b5d772409/research/gilbreath-two-phase-sign-reversal-common-hole-profile.md) uses shifts a and −a with the same normalized hole label. Replace −a by s·a for any nonzero s. For each s, call a nonzero a a shutdown if no normalized hole survives both complete phase charts at both shifts. Group the multipliers by their number of shutdown shifts.

For every prime p>25307 the exact distribution is as follows. Each entry is “shutdown count : number of multipliers.” The generic count covers all remaining nonzero multipliers.

| p mod 8 | Exceptional multipliers | Generic shutdown count |
|---|---|---:|
| 1 | 5:1, 9:14, 11:136, 12:19 | 10 |
| 3 | 1:44, 2:6 | 0 |
| 5 | 5:1, 9:14, 11:140, 12:13, 14:2 | 10 |
| 7 | 1:62, 2:4 | 0 |

In the four-hole cases (p ≡ 3 or 7 mod 8), reversal never shuts down a shift. Doubling or tripling does: s=2, 1/2, 3, 1/3 each closes exactly two shifts. For p ≡ 3, s=33/52 and 52/33 are the only other two-shutdown multipliers. In the two-hole cases, s=1 alone achieves five shutdowns. After excluding identity the best attainable value is nine. The most destructive multiplier in class 5 is 4/3 or 3/4, closing fourteen shifts versus twelve under reversal.

The stabilization bound is sharp: at p=25307 (class 3), forty multipliers close one shift and eight close two, rather than forty-four and six. These statements concern normalized holes in one finite field, not common physical starts or prime packets.

## Exact finite reduction

For a rational shift a let F(a) be the set of common hole labels forbidden at that shift, represented as a bit mask. It vanishes off a finite stock. For a given s, the forbidden mask is F(a) union F(sa). The generic shutdown count is twice the number of masks already full. A pair of nonzero stock shifts (a,b) corrects this generic total at s=b/a by
`[F(a) union F(b) is full] - [F(a) is full] - [F(b) is full]`.
The correction is counted once for each colliding pair. First sum over Q, then discard multiplier entries with zero total correction. For p>438 the original shift labels remain distinct (their cross numerators have absolute value at most 438). Distinct remaining multiplier labels can collide only when p divides their cross numerator. The replay factors these exact integers; the largest possible in-class collision prime is 25307. A collision reduces the number of nonzero deviation addresses, whether or not the corrections cancel. This also explains why the stabilization for arbitrary dilation is later than for a fixed sign.

```js
const H=[[0,0,2,9,17,17],[0,2,2,9,17,17]],R=[[51,65,75,87,95],[51,65,75,87,87]];
const ds={1:[6,2],3:[8,4],5:[2,6],7:[4,8]};
const expected={1:{5:1,9:14,11:136,12:19},3:{1:44,2:6},5:{5:1,9:14,11:140,12:13,14:2},7:{1:62,2:4}};
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function frac(a,b){const g=gcd(a,b)*Math.sign(b);return (a/g)+"/"+(b/g);}
function factor(n){const l=[];for(let p=2;p*p<=n;p+=(p===2?1:2))if(n%p===0){l.push(p);while(n%p===0)n/=p;}if(n>1)l.push(n);return l;}
const mod=(a,p)=>(a%p+p)%p;
function inv(a,p){let b=p,s=1,t=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[s,t]=[t,s-q*t];}if(a!==1)throw Error("inverse");return mod(s,p);}
function histogram(A,base){const h={};for(const v of A)if(v)h[v+base]=(h[v+base]??0)+1;return h;}
for(const m of [1,3,5,7]){
 const D=ds[m],d=Math.min(...D),all=(1<<d)-1,F=new Map;
 for(let i=0;i<2;i++)for(const [j,b] of H[i].map((b,j)=>[j,b]).concat(R[i].map((b,j)=>[6-D[i]+j,b]))){
  for(let t=6-d;t<=5;t++)if(j!==t){const s=frac(35-b,j-t);F.set(s,(F.get(s)??0)|(1<<(t-6+d)));}
 }
 const T=[...F].map(([x,v])=>[...x.split("/").map(Number),v]);
 for(const [a,b] of T)for(const [c,d] of T)if(Math.abs(a*d-b*c)>438)throw Error("shift determinant");
 const base=2*T.filter(([, ,v])=>v===all).length,delta=new Map;
 for(const [a,b,v] of T)for(const [c,d,w] of T){
  const s=frac(c*b,d*a),e=Number((v|w)===all)-Number(v===all)-Number(w===all);
  if(e)delta.set(s,(delta.get(s)??0)+e);
 }
 const D0=[...delta].filter(([,v])=>v).map(([s,v])=>[...s.split("/").map(Number),v]);
 if(JSON.stringify(histogram(D0.map(r=>r[2]),base))!==JSON.stringify(expected[m]))throw Error("distribution");
 const best=new Set();let top=0;
 for(let i=0;i<D0.length;i++)for(let j=0;j<i;j++){
  const [a,b]=D0[i],[c,d]=D0[j];for(const p of factor(Math.abs(a*d-b*c)))if(p>438&&p%8===m)best.add(p);
 }
 for(const p of best)top=Math.max(top,p);
 if(top!==({1:21001,3:25307,5:11117,7:20407})[m])throw Error("last collision");
 if(m===3){const p=top,A=new Map;
  for(const [a,b,v] of D0){const s=mod(a*inv(b,p),p);A.set(s,(A.get(s)??0)+v);}
  if(JSON.stringify(histogram(A.values(),base))!==JSON.stringify({1:40,2:8}))throw Error("sharp exception");
 }
 if(m===3||m===7){
  const got=D0.filter(r=>r[2]===2).map(([a,b])=>a+"/"+b).sort().join();
  const want=(m===3?["33/52","52/33"]:[]).concat(["1/2","2/1","1/3","3/1"]).sort().join();
  if(got!==want)throw Error("maximizers");
 }
}
```
