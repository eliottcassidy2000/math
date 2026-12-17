# The integer obstruction to one alternating chamber on a whole ray

Sources: [Ramanujan's translated rational construction and cubic prime pair](https://github.com/eliottcassidy2000/math/blob/408682506e326e6cea2884fe11f1fd203d592d46/research/ramanujan-gilbreath-krawtchouk-chambers-and-triangular-pell-shells.md) and [the universal single-window dyadic lift](https://github.com/eliottcassidy2000/math/blob/0ef13fa6d51aaac0f2c97ed92142f3792133c043/research/gilbreath-universal-dyadic-stencil-dilation-and-midpoint-erasure.md).

Let a_i be a nonnegative integer row immediately before a fold, and b_i=|a_{i+1}-a_i|>0 its successor. Suppose the signs of the differences in a alternate. Then b cannot be strictly monotone on the entire half-line. A strictly decreasing positive integer b exhausts its first value. If b strictly increases and the first sign is positive, a_{2k}=a_0−Σ_{j<k}(b_{2j+1}−b_{2j})≤a_0−k. If the first sign is negative, apply the same inequality to the row started at a_1. Either way a eventually becomes negative. The same proof works on any fixed lattice of positive mesh, after rescaling.

Finite version: for L successive magnitudes, strict decrease forces b_0≥L; strict increase forces a_0≥floor(L/2) for first sign +, and a_0≥b_0+floor((L−1)/2) for first sign −. These require just the alternating gate and the next uniform gate, not any of the later folds. Thus the rational translated construction cannot be scaled once into a single integer tape in *that chamber*. It is still scalable on every finite prefix. This is not an obstruction to the same apex polynomial arising from other sign chambers, including on individual runs of actual primes.

## Consecutive-prime checks

Normalize the first apex coefficient to +1. Enumerate strict windows with each prime greater than 2 and less than the stated cutoff; strict means no tied comparison at any fold.

- At alternating fold r=4 (width 9), there are exactly **17** windows below 50,000,000 with weights of (1−z²)^4. The earliest starts at 2,292,959 and has offsets (0,8,54,78,104,110,144,152,162). No two of the 17 windows share all five visible offsets.
- At r=5 (width 11) the analogous cutoff gives zero windows. This is a census for a named stencil, not an impossibility theorem.
- In the distinct dyadic midpoint problem, at depth 8 the four-site optimum actually occurs on **88** windows below 10,000,000. The first starts at 214,967 with offsets (0,20,26,84,96,110,120,156,174) and weights (1,0,−2,0,0,0,2,0,−1). Thus the midpoint vanishes on actual consecutive primes even with only four live coefficients. All 88 visible-offset signatures are distinct. At depth 16 no window below the same cutoff hits the named lifted stencil; this does not exclude other four-site patterns or larger starts.

The width-nine example erases four odd slots but *keeps* the midpoint; the dyadic example erases the midpoint too. Neither is a prime-2-wall argument.

## Replay (JavaScript)

```js
const alternating=(M,rr)=>{const c=new Uint8Array(M),p=[];for(let i=2;i<M;i++)if(!c[i]){p.push(i);if(i*i<M)for(let j=i*i;j<M;j+=i)c[j]=1;}
const out={};for(const r of rr){const m=2*r,s=new Int8Array(m*m),x=new Int32Array(m+1),b=new Int32Array(m+1),w=new Int32Array(m+1);let want=[1];for(let k=0;k<r;k++)want=Array.from({length:2*k+3},(_,i)=>(want[i]??0)-(want[i-2]??0));let hits=[], n=0, first=null,ncoll=0,coll=null,seen=new Map(),kmax=0;for(let i=1;i+m<p.length;i++){for(let j=0;j<=m;j++)x[j]=p[i+j];let good=true;for(let d=0;d<m&&good;d++)for(let j=0;j<m-d;j++){const z=x[j+1]-x[j];if(!z){good=false;break;}s[d*m+j]=Math.sign(z);x[j]=Math.abs(z);}if(!good)continue;
w.fill(0);w[0]=1;for(let d=m-1;d>=0;d--){b.fill(0);for(let j=0;j<m-d;j++){let h=w[j]*s[d*m+j];b[j]-=h;b[j+1]+=h;}w.set(b);}if(want.some((v,j)=>w[j]!==w[0]*v))continue;n++;hits.push(p[i]);const a=p.slice(i,i+m+1).map(v=>v-p[i]),key=a.filter((v,j)=>j%2===0).join(),odd=a.filter((v,j)=>j%2===1),old=seen.get(key)||[];first??=[p[i],a,Array.from(w)];for(const z of old)if(odd.some((v,j)=>v!==z.odd[j])){ncoll++;const score=odd.filter((v,j)=>v!==z.odd[j]).length;if(score>kmax){kmax=score;coll=[z.p,p[i],z.a,a,Array.from(w)];}}old.push({p:p[i],a,odd});seen.set(key,old);}
out[r]={hits,n,first,ncoll,coll,kmax};}return out;};
const midpoint=(M,rr)=>{const c=new Uint8Array(M),p=[];for(let i=2;i<M;i++)if(!c[i]){p.push(i);if(i*i<M)for(let j=i*i;j<M;j+=i)c[j]=1;}
const out={};for(const r of rr){const m=r,s=new Int8Array(m*m),x=new Int32Array(m+1),b=new Int32Array(m+1),w=new Int32Array(m+1);const want=Array.from({length:m+1},(_,i)=>i===0?1:i===m/4?-2:i===3*m/4?2:i===m?-1:0);let n=0, first=null,ncoll=0,coll=null,seen=new Map(),kmax=0;for(let i=1;i+m<p.length;i++){for(let j=0;j<=m;j++)x[j]=p[i+j];let good=true;for(let d=0;d<m&&good;d++)for(let j=0;j<m-d;j++){const z=x[j+1]-x[j];if(!z){good=false;break;}s[d*m+j]=Math.sign(z);x[j]=Math.abs(z);}if(!good)continue;
w.fill(0);w[0]=1;for(let d=m-1;d>=0;d--){b.fill(0);for(let j=0;j<m-d;j++){let h=w[j]*s[d*m+j];b[j]-=h;b[j+1]+=h;}w.set(b);}if(want.some((v,j)=>w[j]!==w[0]*v))continue;n++;const a=p.slice(i,i+m+1).map(v=>v-p[i]),key=a.filter((v,j)=>want[j]).join(),odd=a.filter((v,j)=>!want[j]),old=seen.get(key)||[];first??=[p[i],a,Array.from(w)];for(const z of old)if(odd.some((v,j)=>v!==z.odd[j])){ncoll++;const score=odd.filter((v,j)=>v!==z.odd[j]).length;if(score>kmax){kmax=score;coll=[z.p,p[i],z.a,a,Array.from(w)];}}old.push({p:p[i],a,odd});seen.set(key,old);}
out[r]={n,first,ncoll,coll,kmax};}return out;};
const a=alternating(50000000,[4,5]), b=midpoint(10000000,[8,16]);
if(a[4].n!==17||a[4].first[0]!==2292959||a[4].ncoll!==0||a[5].n!==0||
   b[8].n!==88||b[8].first[0]!==214967||b[8].ncoll!==0||b[16].n!==0)
 throw Error("census mismatch");
console.log(a,b);
```
