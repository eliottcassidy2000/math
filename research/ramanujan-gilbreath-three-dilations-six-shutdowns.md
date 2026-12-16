# Three dilations shut exactly six shifts in the four-hole model

The [two-dilation census](https://github.com/eliottcassidy2000/math/blob/7b9e447d820c4634632ded241a278fc1caa55d4d/research/gilbreath-two-phase-arbitrary-dilation-shutdown-sharp-stabilization.md) shows that two dilations close at most two shifts in the four-hole phase classes. With **three distinct dilations**, the sharp upper count is **six**, over the rational collision chart and at every odd prime p>3,743,547,392 in classes 3 or 7 modulo 8. The bound on p is sufficient, not sharp. Up to permuting the reference charts and common scaling, the only optimal triples are:
* class 3: {1,2,4} and {1,2,−2};
* class 7: {1,2,4} and {1,2,−4}.

No triple reaches six merely by pooling its three pair-shutdown lists: their union has size at most five over all choices. For {1,2,4}, four closed shifts come from pairs and two are genuinely triple-only. The signed optimum in either class uses three closures of each kind. This concerns the same normalized hole label at all three dilations, **not** the same physical start or prime occurrence.

## Finite optimization and characteristic bound

The forbidden set F(a) is the bitmask obtained from the two finite end strips, as in the linked two-dilation proof. In these two classes no single mask is full. For a ratio s define P(s)={a:F(a) union F(sa) is full}. All its elements have both arguments in the stock. For the normalized triple (1,s,t), the closures already visible in some pair are exactly
```
P(s) union P(t) union s^(-1) P(t/s).
```
The remaining closures have three nonempty masks, no pair full, and triple union full. Enumerate their ordered triples of stock addresses (a,b,c) and charge each to the ratio pair (b/a,c/a). These charges are disjoint from the pair contribution, and each counts exactly one base shift.

There are only two ways an optimizer can beat two closures: it has a genuinely triple-only charge, or at least two of the three pair ratios are in P's support. A single nonempty pair list has at most two entries. Thus it suffices to test the charged ratio pairs and the triples obtained by gluing two supported pair ratios. This avoids enumerating a finite interval of potential integer multipliers, which could miss fractional or very large ones.

To transport the finite calculation to a prime, let Q be all ratios of stock addresses, and enlarge Q by products of two supported pair ratios and by 1. The supported ratios are closed under inversion. Every candidate coordinate and its ratio t/s lie in this enlarged set. Comparing a shifted pair-shutdown base to another only requires checking whether a ratio of two stock addresses equals s, also inside this set. Both numerators and denominators in the enlarged set have absolute value at most 43,264. Therefore p>2 times 43,264 squared preserves all their equalities and inequalities and avoids every denominator; stock addresses themselves are also distinct by the old 438 determinant bound. A finite-field optimizer with at least three closures must arise by one of the same two construction rules. Hence the rational optima and their classification transfer verbatim, without claiming the lower stabilization bound is sharp.

## Exact replay

The H, R and D arrays below are the half-offset chart of the linked two-dilation calculation. Each ordered optimum is checked against the orbit of one of the two displayed triples.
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

const mul=(a,b)=>{const [x,y]=a.split("/").map(Number),[z,t]=b.split("/").map(Number);return frac(x*z,y*t)};
const div=(a,b)=>{const [x,y]=a.split("/").map(Number),[z,t]=b.split("/").map(Number);return frac(x*t,y*z)};
const results=[3,7].map(m=>{
 const D=ds[m],d=Math.min(...D),all=(1<<d)-1,F=new Map;
 for(let i=0;i<2;i++)for(const [j,b] of H[i].map((b,j)=>[j,b]).concat(R[i].map((b,j)=>[6-D[i]+j,b]))){
  for(let t=6-d;t<=5;t++)if(j!==t){const s=frac(35-b,j-t);F.set(s,(F.get(s)??0)|(1<<(t-6+d)));}
 }
 const A=[...F],P=new Map,T=new Map,C=new Set;
 for(const [a,u] of A)for(const [b,v] of A)if((u|v)===all){const s=div(b,a);if(!P.has(s))P.set(s,[]);P.get(s).push(a);}
 for(const [a,u] of A)for(const [b,v] of A)if((u|v)!==all)
  for(const [c,w] of A)if((u|v|w)===all&&(u|w)!==all&&(v|w)!==all){
   const s=div(b,a),t=div(c,a),key=s+";"+t;T.set(key,(T.get(key)??0)+1);
  }
 for(const key of T.keys())C.add(key);
 for(const s of P.keys())for(const t of P.keys()){C.add(s+";"+t);C.add(s+";"+mul(s,t));C.add(div(s,t)+";"+s);}
 const U=new Set(['1/1']);for(const [a] of A)for(const [b] of A)U.add(div(a,b));for(const a of P.keys())for(const b of P.keys())U.add(mul(a,b));
 for(const x of U)if(x.split('/').some(y=>Math.abs(Number(y))>43264))throw Error('bound');
 let out={},best=0,good=[],maxP=0;
 for(const key of C){
  const [s,t]=key.split(";");if(s===t||s==="1/1"||t==="1/1")continue;
  const count=new Set([...(P.get(s)??[]),...(P.get(t)??[]),...(P.get(div(t,s))??[]).map(a=>div(a,s))]).size;
  const z=count+(T.get(key)??0);out[z]=(out[z]??0)+1;maxP=Math.max(count,maxP);
  if(z>best){best=z;good=[key];}else if(z===best)good.push(key);
 }
 const rep=m===3?["2/1;-2/1","2/1;4/1"]:["2/1;-4/1","2/1;4/1"];
 const orbit=([b,c])=>{const S=["1/1",b,c];return S.flatMap(a=>{const q=S.filter(x=>x!==a).map(x=>div(x,a));return [q.join(";"),q.reverse().join(";")]})};
 const want=rep.flatMap(x=>orbit(x.split(";"))).sort().join(",");
 if(best!==6||good.sort().join(",")!==want||maxP!==5)throw Error("optimum");
 return {m,best,good,out,maxP};
});```
