# Width seven: actual-prime cubic-moment scan through 10^8

Inspired by [the genuine two-moment collision at width six](https://github.com/eliottcassidy2000/math/blob/9908996095f7c2344b90e2ee7984b458b3bde94b/research/littlewood-gilbreath-two-moment-alias-on-actual-primes.md). This is a finite negative search, plus a concrete near miss. The [span-63 integer templates](https://github.com/eliottcassidy2000/math/blob/78f22f3875ac0b13fc267f57108dfebcfbb97962/research/hardy-gilbreath-width-seven-sharp-span-and-mod-four.md) are not a prime realization.

Among **5,761,447** width-seven windows of consecutive odd primes ending below 10^8, there were **6,066 pairs** of different half-offset vectors with the same three pins and same first three exact offset moments. Pairs here count actual windows, not distinct shape pairs. None shared the complete comparison tape while having different apices. Among the different-apex pairs the smallest tape distance was **three signs**, reached by eight pairs.

A closest pair starts at 5,901,433 and 282,913, with half-offsets

```
0 2 24 27 35 38 44 47
0 2 23 30 32 39 44 47
```

Its apices are 1 and 5, and all three differing signs are in the first comparison row: `+-+-+-` versus `+--+--`. Every later comparison matches, including the ties. Thus retaining the entire higher comparison triangle does not separate these actual windows. It is essential that the first comparison row is not included in this last statement.

## Exact replay

The hash only indexes candidates; every reported equality is tested on exact integer values. The half-span guard in the replay keeps the integer squares and cubes within the exact Number range. Prime 2 is excluded because the half-offset convention is for odd-prime windows.

```js

function run(N){
  const s=new Uint8Array((N>>1)+1);for(let p=3;p*p<=N;p+=2)if(!s[p>>1])for(let i=p*p;i<=N;i+=2*p)s[i>>1]=1;
  const P=new Int32Array(Math.ceil(1.3*N/Math.log(N)));let n=0;
  for(let p=3;p<=N;p+=2)if(!s[p>>1])P[n++]=p;
  if(n>P.length)throw Error("capacity");
  const bank=new Int32Array(1<<Math.ceil(Math.log2(n*1.5)));
  const next=new Int32Array(n),hashes=new Uint32Array(n);
  function row(i){return Array.from({length:8},(_,k)=>(P[i+k]-P[i])/2);}
  function stats(x){let a=0,b=0,c=0;for(let i=2;i<=5;i++){a+=x[i];b+=x[i]**2;c+=x[i]**3;}return [x[1],x[6],x[7],a,b,c];}
  function obs(x){let y=x.slice(1).map((z,i)=>z-x[i]),t=0;while(y.length>1)y=y.slice(1).map((z,i)=>{let d=z-y[i];t=t*3+1+Math.sign(d);return Math.abs(d);});return [t,y[0]];}
  let out=[], collisions=0, exact=0, distinct=0, dd={},closest=[];
  for(let i=0;i+7<n;i++){
    const x=row(i);if(x[7]>10000)throw Error('half-span bound');const a=stats(x);let h=2166136261;
    for(const z of a)h=Math.imul(h^z,16777619);h=(h^h>>>16)>>>0;
    const k=h&(bank.length-1);
    for(let j0=bank[k];j0;j0=next[j0-1]){const j=j0-1;if(hashes[j]!==h)continue;collisions++;
      const y=row(j),b=stats(y);if(!a.every((z,k)=>z===b[k]))continue;
      exact++;if(x.every((z,k)=>z===y[k]))continue;distinct++;
      const X=obs(x),Y=obs(y);if(X[1]!==Y[1]){let a=X[0],b=Y[0],d=0;while(a||b){d+=(a%3)!==(b%3);a=Math.floor(a/3);b=Math.floor(b/3);}dd[d]=(dd[d]||0)+1;if(!d)out.push([P[i],P[j],x,y,X,Y]);if(!closest.length||d<closest[0])closest=[d,P[i],P[j],x,y,X,Y];}
    }
    hashes[i]=h;next[i]=bank[k];bank[k]=i+1;
  }
  return {N,n,collisions,exact,distinct,dd,closest,out};
}
const got=run(100000000);
if (got.n!==5761454 || got.distinct!==6066 || got.out.length || got.closest[0]!==3 || got.dd[3]!==8) throw Error(JSON.stringify(got));
console.log(got);
```
