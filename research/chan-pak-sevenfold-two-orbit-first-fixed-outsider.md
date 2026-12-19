# First six global two-orbit primes, including the first added fixed vertex

For strong tournaments with 7p Hamilton paths and at least two moved seven-orbits, the complete list through 9,238,699 is
```
p          2158693 2163467 3513421 3520009 3550843 9238699
order           14      14      14      14      14      15
classes          2       1       2       2       1       2
```
The first five are the complete fourteen-vertex list [computed by Euler](https://github.com/eliottcassidy2000/math/blob/8e6ca357936d4f60eba150a86f0b734f13798fc6/research/euler-chan-pak-two-orbit-second-prime-and-converse.md). The sixth is the first new prime produced by a fixed outsider. Its two witnesses are converses.

## Bound the number of outsiders

By [ordered merging](https://github.com/eliottcassidy2000/math/blob/a0e0fbb30ca593d30c303e7f3a1a4ee8d104f74e/research/chan-pak-sevenfold-two-moving-orbits-global-threshold.md), a third orbit costs at least 117,458,425 in H/7. If the pair interacts uniformly, independent rotations force 49|H, so it cannot occur on this prime lane. A strong extension of the interacting core S by only uniformly attached outsiders costs at least 10,739,056 in H/7. In the range of interest, therefore, a tournament larger than its core has a mixed fixed outsider x, giving a strong fifteen-vertex subtournament S'.

If the full tournament is larger than S', there is either another single vertex y mixed to S' or a two-vertex cycle of uniform outsiders around S'. The latter costs at least (15+2)·(H(S')/7), by the path insertion count [from the fourteen-vertex argument](https://github.com/eliottcassidy2000/math/blob/a0e0fbb30ca593d30c303e7f3a1a4ee8d104f74e/research/chan-pak-sevenfold-two-moving-orbits-global-threshold.md), and H(S')/7≥2,695,086. The former gives one of the sixteen-vertex strong charts in the replay. All have H/7≥9,906,467 among the charts whose fifteen-vertex parent lies at or below 9,238,699. This conditional restriction on the parent suffices by monotonicity; the stated number is not being claimed as a minimum over parents above the cutoff.

## Replay and the first outsider

The core census tracks directed cross transitions, so the mixed first-outside counts in H/7 are h+X or h+Y on a chart [L,R,z,h,X,Y]. Below and including the cutoff, a mixed first insertion yields just one prime, 9,238,699. Its two canonical fixed-attachment keys are `123|145|107|2` and `123|145|10|1`. The attachment bit says which cyclic shores are beaten by the fixed vertex. Taking the converse complements that bit mask and reverses the internal differences and cross directions. Common multipliers, shore translation, optional shore swap, and permutation of the fixed vertices are the complete chart isomorphisms on the prime lane (ordinary automorphism group exactly C7).

For the second insertion, retain only charts where x already gives an eligible strong parent. Attachment y=0 is allowed only if y beats x, and y=3 only if x beats y. The other two attachments are already mixed to the core. Canonicalizing the pair of fixed vertices gives 126 strong sixteen-vertex charts to test. Starting DP at 0 and 7 with weight 7 and at each fixed vertex with weight 1 accounts for all starts; the final count is divided by 7. This establishes both completeness and the first change of tournament order in this prime lane.

Exact standalone two-stage replay:
```js
const {all}=(function(){
function prime(n){if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;}
function scan(a){
 const n=14,M=(1<<n)-1,N=(M+1)*n,D=new Float64Array(N),X=new Float64Array(N),Y=new Float64Array(N);
 for(let i of [0,7])D[(1<<i)*n+i]=1;
 for(let s=1;s<=M;s++)for(let i=0;i<n;i++){const k=s*n+i,p=D[k];if(!p)continue;const x=X[k],y=Y[k];
 for(let z=a[i]&~s;z;z&=z-1){const b=z&-z,j=31-Math.clz32(b),t=(s|b)*n+j;D[t]+=p;X[t]+=x+(i<7&&j>=7?p:0);Y[t]+=y+(i>=7&&j<7?p:0);}}
 let h=0,x=0,y=0;for(let i=0;i<n;i++){const k=M*n+i;h+=D[k];x+=X[k];y+=Y[k];}return [h,x,y];
}
const skew=Array.from({length:8},(_,z)=>[1,2,3].map((d,i)=>(z>>i&1)?7-d:d));const rot=z=>((z<<1)&127)|(z>>6);
let best=[Infinity], best1=[Infinity], min=[Infinity],min1=[Infinity],all=[];
for(const L of [[1,2,3],[1,2,4]])for(const R of skew)for(let z=1;z<127;z++){
 let ok=true;for(let i=rot(z);i!==z;i=rot(i))if(i<z){ok=false;break;}if(!ok)continue;
 const a=Array(14).fill(0);for(let i=0;i<7;i++)for(let j=0;j<7;j++){const d=(j-i+7)%7;if(L.includes(d))a[i]|=1<<j;if(R.includes(d))a[i+7]|=1<<(j+7);if(z>>d&1)a[i]|=1<<(j+7);else a[j+7]|=1<<i;}
 const [h,x,y]=scan(a), rec=[L,R,z,h,x,y];all.push(rec);
 if(h<min[0])min=[h,rec];if(h<best[0]&&prime(h))best=[h,rec];
 for(const d of [x,y]){if(h+d<min1[0])min1=[h+d,rec];if(h+d<best1[0]&&prime(h+d))best1=[h+d,rec];}
}
return {best,best1,min,min1,all};

})();
const result=(function(all){
const cap=9238699, md=x=>(x%7+7)%7, D=new Float64Array(16<<16);
function prime(n){for(let i=2;i*i<=n;i++)if(n%i===0)return false;return n>1;}
function canon(L,R,mask){let out=[];for(const f of [false,true])for(let c=1;c<7;c++)for(let t=0;t<7;t++){let b=0;for(let i=0;i<7;i++)if(f?!(mask>>md(-i)&1):(mask>>i&1))b|=1<<md(c*i+t);const go=a=>a.map(i=>md(c*i)).sort((a,b)=>a-b).join("");out.push([go(f?R:L)+"|"+go(f?L:R)+"|"+b,f]);}return out;}
function H(a){D.fill(0);for(const i of [0,7,14,15])D[(1<<i)*16+i]=i<14?7:1;for(let s=1;s<65536;s++)for(let b=s;b;b&=b-1){const i=31-Math.clz32(b&-b),p=D[s*16+i];if(p)for(let z=a[i]&~s;z;z&=z-1){const u=z&-z;D[(s|u)*16+31-Math.clz32(u)]+=p;}}return D.slice(-16).reduce((a,b)=>a+b,0)/7;}
const seen=new Set,hits=new Map;let min=[Infinity];
for(const [L,R,z,h,X,Y] of all){
 if(h+Math.min(X,Y)>cap)continue;const a=Array(16).fill(0), charts=canon(L,R,z);
 for(let i=0;i<7;i++)for(let j=0;j<7;j++){const d=md(j-i);if(L.includes(d))a[i]|=1<<j;if(R.includes(d))a[i+7]|=1<<(j+7);if(z>>d&1)a[i]|=1<<(j+7);else a[j+7]|=1<<i;}
 for(const x of [1,2])for(let y=0;y<4;y++)for(const e of [0,1]){
  if(h+(x===1?X:Y)>cap||y===0&&e||y===3&&!e)continue;
  let ks=[];const sw=x=>((x&1)<<1)|(x>>1);for(const [k,f] of charts){const p=f?sw(x):x,q=f?sw(y):y;ks.push(k+'|'+p+q+e,k+'|'+q+p+(1-e));}
  const key=ks.sort()[0];if(seen.has(key))continue;seen.add(key);const b=a.slice();
  for(let i=0;i<14;i++)for(let j=0;j<2;j++)if((j?y:x)>>(i>=7?1:0)&1)b[14+j]|=1<<i;else b[i]|=1<<(14+j);
  b[e?14:15]|=1<<(e?15:14);const q=H(b);if(!Number.isInteger(q))throw Error('rotation');
  if(q<min[0])min=[q,key];if(q<=cap&&prime(q)){if(!hits.has(q))hits.set(q,[]);hits.get(q).push(key);}
 }}
return {min,test:seen.size,hits:[...hits].sort((a,b)=>a[0]-b[0])};
})(all);
if(result.min[0]!==9906467||result.test!==126||result.hits.length)throw Error("sixteen-vertex frontier");
function isPrime(n){for(let j=2;j*j<=n;j++)if(n%j===0)return false;return n>=2;}
const corePrimes=[...new Set(all.map(x=>x[3]).filter(isPrime))].sort((a,b)=>a-b);
const primes=all.flatMap(([l,r,z,h,x,y])=>[h+x,h+y]).filter(n=>n<=9238699&&isPrime(n));
if(corePrimes.join()!=="2158693,2163467,3513421,3520009,3550843"||primes.length!==4||primes.some(p=>p!==9238699))throw Error("prime list");
```
