# No seven-spacing prime core through 10^19

I extended the [33-site shared-core exclusion](https://github.com/eliottcassidy2000/math/blob/5548fa35642ed86558f916cc37ce77b228c3c476/research/weil-gilbreath-seven-zero-charge-spacings-no-prime-core-through-quintillion.md) by one decade. None of the four [admissible seven-spacing depth-five bursts](https://github.com/eliottcassidy2000/math/blob/4df777bfa3d6131ba191895afecce6b0584a365b/research/riemann-gilbreath-seven-spacing-burst-rigid-core.md) occurs with last prime ≤10^19. The shared interior alone has no required-prime translation, without imposing either endpoint or the absence of interloping primes.

Use odd start residues 1493 and 863 modulo 2310 for the common interior, span 288. The wheel through 37 gives 6,930 classes, as before. Lifting the quotient through 53 leaves 179,647,002 in-range translations. Requiring the endpoint units through 397 leaves **174**. Exact base-two strong compositeness witnesses exclude all 174. The test is only used in the direction that proves a site composite. Starts at most 397 are checked separately by trial division, so a site equal to a sieve prime is not incorrectly excluded.

## The final test cannot be replaced by two fixed sites

Keep the 397-wheel filter unchanged and ask how many *fixed* positions can cover the remaining 174 translations using the exact base-two witnesses. No single position or pair works. For example, the best individual sites, offsets 114 and 150, each leave 32 candidates. Their leftover sets are not necessarily the same; all 528 pairs were checked and none covers the whole set. This is a statement about this final base-two certificate, not about arbitrary compositeness tests. In particular it does not claim that passers at these individual sites are prime.

The added prime 53 is checked directly while building the quotient wheel. Pruning a partial residue above the quotient ceiling is sound because every later CRT lift only adds nonnegative multiples of the preceding wheel modulus. The outer quotient bound is computed by BigInt; all inner quotient arithmetic is below 2^53. Using the shared core rather than all four words keeps the final exclusion independent of the two exterior gaps.

```js

function core(X){
 const O=[0,8,20,24,30,38,44,48,60,74,84,86,98,108,114,128,140,150,158,164,176,186,200,206,210,216,218,228,240,254,266,276,288],P=[];
 for(let j=2;j<=397;j++)if(P.every(p=>j%p))P.push(j);
 const R=P.map(p=>{const a=new Uint8Array(p);a.fill(1);for(const v of O)a[(p-v%p)%p]=0;return [p,a]});
 let M=2310,V=[1493,863];
 for(const [p,a] of R.filter(z=>z[0]>=13&&z[0]<=37)){
   const W=[];for(const v of V)for(let j=0;j<p;j++){const z=v+j*M;if(a[z%p])W.push(z);}V=W;M*=p;
 }
 const lead=R.filter(x=>x[0]>=41&&x[0]<=53),tail=R.filter(x=>x[0]>53);
 const B=X-288n,T=BigInt(M);
 function mr(N){
   let d=N-1n,j=0,a=2n,w=1n;while(!(d&1n)){d>>=1n;j++;}
   for(;d;d>>=1n,a=a*a%N)if(d&1n)w=w*a%N;
   if(w===1n||w===N-1n)return true;while(--j){w=w*w%N;if(w===N-1n)return true;}return false;
 }
 const small=[];for(let z=3;z<=397;z+=2)if(O.every(o=>P.every(p=>z+o===p||(z+o)%p)))small.push(z);
 const finalists=[],hits=[],counts=[0,0,0];
 for(const v of V){
   const max=Number((B-BigInt(v))/T);if(max<0)continue;
   const convert=([p,a])=>{const b=new Uint8Array(p),x=v%p,m=M%p;for(let t=0;t<p;t++)b[t]=a[(x+m*t)%p];return [p,b];};
   const H=tail.map(convert);
   let Q=1,W=[0];
   for(const [p,a] of lead.map(convert)){
    const A=[];for(const w of W)for(let j=0,z=w;j<p&&z<=max;j++,z+=Q)if(a[z%p])A.push(z);
    W=A;Q*=p;
   }
   outer:for(const w of W)for(let x=w;x<=max;x+=Q){
    counts[0]++;
    for(let j=0;j<H.length;j++)if(!H[j][1][x%H[j][0]])continue outer;
    const z=BigInt(v)+T*BigInt(x);if(z<=397n)continue;
    counts[1]++;
    const row=O.map(o=>!mr(z+BigInt(o)));
    finalists.push(row);if(!row.some(Boolean))hits.push(String(z));
   }
 }
 function covers(indices){return finalists.every(r=>indices.some(j=>r[j]));}
 const one=O.filter((_,i)=>covers([i])),two=[];
 for(let i=0;i<O.length;i++)for(let j=i+1;j<O.length;j++)if(covers([i,j]))two.push([O[i],O[j]]);
 const best=O.map((o,i)=>[o,finalists.reduce((a,r)=>a+(!r[i]),0)]).sort((a,b)=>a[1]-b[1]);
 return {X:String(X),M,classes:V.length,counts,small,hits,one,two:two.slice(0,50),pairs:two.length,best};
}

const z=core(10n**19n);
if(z.M!==7420738134810 || z.classes!==6930 ||
   z.counts.slice(0,2).join()!=="179647002,174" ||
   z.small.length || z.hits.length || z.one.length || z.pairs!==0)
 throw Error(JSON.stringify(z));
console.log(z);
```

This is a finite prime exclusion for the bounded interior pattern. It does not decide whether the admissible core occurs at sufficiently large starts or establish the anchored Gilbreath wall.
