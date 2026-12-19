# Distinct twin labels of the Gilbreath alias census

The [prefix census through 10,000](https://github.com/eliottcassidy2000/math/blob/147799cb4e381d1e48ad64ae29b4c6deff5b85fa/research/gilbreath-all-prime-one-append-alias-through-10000-prefixes.md) counts 254 qualifying prefixes. Their 235 distinct twin pairs split into 216 occurring for one prefix and 19 occurring for two. So the right-edge sum is not injective even on qualifying prefixes. Infinitely many qualifying prefixes would still force infinitely many twin pairs, since the sum is at least the last prefix prime and tends to infinity. This finite replay does not establish that infinitude or the Gilbreath conjecture.

```js
const cap=1000000,N=10000,a=new Uint8Array(cap+1);
for(let i=2;i*i<=cap;i++)if(!a[i])for(let j=i*i;j<=cap;j+=i)a[j]=1;
const p=[];for(let i=2;i<=cap&&p.length<N;i++)if(!a[i])p.push(i);
const edge=new Int32Array(N),hits=new Map(),hist={};
for(let k=1;k<=N;k++){
 let u=p[k-1],S=u;
 for(let j=0;j<k-1;j++){const old=edge[j];edge[j]=u;u=Math.abs(u-old);S+=u;}
 edge[k-1]=u;
 if(k>=2&&!a[S+1]&&!a[S+3])hits.set(S,(hits.get(S)??0)+1);
}
for(let m of hits.values())hist[m]=(hist[m]??0)+1;
if(hits.size!==235||hist[1]!==216||hist[2]!==19)throw Error(JSON.stringify(hist));
```
