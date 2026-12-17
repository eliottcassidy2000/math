# A deep Pascal syndrome bound with finitely many high phases

Every prime-edge endpoint at or beyond **18,474,371** has at least **36,387 odd drivers at depth 1,048,576 or later**. At or beyond **151,420,231**, at least **36,451** lie at depth **8,388,608 or later**. The second improves the 32,196 bound using the [same prime prefix](https://github.com/eliottcassidy2000/math/blob/d037c590b7e8fee9345ff85fa8bce6935b614a38/research/gilbreath-prime2-deep-anchor-65536-double-weight.md): use three width-32,768 windows in place of one width-65,536 window. These bounds survive arbitrary positive integer completions. They veto a dominating driver strictly shallower than the respective cutoff if its height is at most 36,388 or 36,452, respectively. They do not prove the next gap fits or rule out all holes.

The [three-block syndrome cost](https://github.com/eliottcassidy2000/math/blob/cd24833619921bb9d1ea7a05a71343a2cf4db0b0/research/gilbreath-three-block-exact-pascal-syndrome-73087.md) applies unchanged to the first 4M−1 bits of the *row-D parity word*, with D a power of two: row D starts with the difference-XOR of two anchored gap tapes separated by D. This is the [dyadic difference transfer](https://github.com/eliottcassidy2000/math/blob/35c55b9abeb172349f3e93684cfe26901af2d2be/research/gilbreath-prime2-deep-dyadic-difference-weight-anchor.md). Its right-edge depth k corresponds to original depth D+k, exactly. This does not add overlapping shallow and deep budgets.

For offsets 0,4096,…,28672 beyond each stated depth, the exact replay reports:
```
1048576: 36387,31810,27235,22691,18111,13554,9003,4461
8388608: 36451,31829,27244,22646,18027,13498,9001,4448
```

## General finite-phase lemma

For h consecutive high addresses q,…,q+h−1, put P equal to the least power of two at least h. A high driver index v contributes a binary pattern of length h, with position j set iff v is a submask of q+j. For each nonzero pattern record the **least** v producing it. To get a uniform lower bound for tail mass using these h equations, it suffices to test the 2P phases q=0,…,2P−1, *even for an arbitrary deep cutoff*. More precisely, at q and r=q mod 2P the sets of patterns agree, and the least v for each pattern at r is no greater than at q.

Proof: the patterns are intersections of individual bit tests. The low bits below P are identical in both phases. Above those bits, if the interval does not cross a multiple of P all tests are constant and only the all-ones test matters for a nonzero pattern. If it does cross, there is a single split between consecutive high quotients B and B+1. The first zero bit of B becomes one (a test of the right side), while any trailing one bits become zero (a test of the left side). When B is even the right test first occurs at weight P and the left test is absent. When B is odd the left test occurs at P and the right test first occurs at weight at least 2P. Replacing B by 0 or 1 accordingly preserves the vocabulary of tests and can only reduce their least weights. Intersections inherit this inequality. The all-ones test costs zero in mask address (choose no bits).

For each low lane u and requested depth T, assign an XOR edge cost zero if the pattern has a representative v with vM+u<T, else one. The shortest path from zero to the observed syndrome is precisely the minimum number of drivers at depth T or later for **those equations**: there is never a need to use a pattern twice, since identical contributions cancel, and different patterns have distinct chosen representatives. The lower phase r can therefore only reduce cost. Price **all lanes at the same phase before minimizing**; changing the phase from lane to lane loses the coupling. This also describes the relationship to [the disjoint high-bit cube](https://github.com/eliottcassidy2000/math/blob/9b8c462ae83f5ee3e694e30adde457fc7c87a8cd/research/littlewood-gilbreath-rooted-disjoint-pascal-slice-budgets.md): a complete aligned cube exposes disjoint patterns directly; a shorter sequence can retain a nontrivial minimum-cost combination.

## Replay of shifted prime anchors

```js
function cert(M,depth,L){
 const N=depth+4*M-1,z=new Uint8Array((L>>>4)+1), b=new Uint8Array(N);
 const mark=x=>z[x>>>4]&(1<<((x>>>1)&7));
 for(let p=3;p*p<=L;p+=2)if(!mark(p))for(let x=p*p;x<=L;x+=2*p)z[x>>>4]|=1<<((x>>>1)&7);
 let k=0,lastPrime=3;for(let p=5;p<=L&&k<N;p+=2)if(!mark(p)){b[k++]=((p-lastPrime)/2)&1;lastPrime=p;}
 if(k<N)throw Error("prime limit");
 const g=Uint8Array.from({length:4*M-1},(_,i)=>b[4*M-2-i]^b[depth+4*M-2-i]);
 function direct(k){let w=g.slice(k,k+M);for(let t=1;t<M;t*=2)for(let i=0;i<M;i+=2*t)for(let j=0;j<t;j++)w[i+t+j]^=w[i+j];return w}
 const C=Array.from({length:3},(_,b)=>{const w=new Uint32Array(M>>>5);direct(b*M).forEach((a,i)=>w[i>>>5]|=a<<(i&31));return w});
 const [A,B,D]=C,last=A.length-1, stride=M/256, best=Array.from({length:8},()=>[Infinity,-1]);
 const wt=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24};
 for(let s=0;s<M;s++){
  let mass=0,d2=0,d3=0;
  for(let j=last;j>=0;j--){
   const a=A[j],b=B[j],c=D[j];mass+=wt(a|b|c);d2+=wt((a&~b)|(b&c&~a));d3+=wt(b&~c);
   if((j&(stride-1))===0){let n=mass+Math.min(d2,d3),k=j/stride;if(n<best[k][0])best[k]=[n,s,d2<=d3?2:3]}
  }
  if(s%16381===0||s===M-1)for(let h=0;h<3;h++){let t=direct(s+h*M);for(let j=0;j<M;j++)if(((C[h][j>>>5]>>>(j&31))&1)!==t[j])throw Error("update")}
  if(s===M-1)break;
  for(let h=0;h<3;h++){
   let X=C[h],i=h*M+s,hi=(X[last]>>>31)^g[i]^g[i+M];
   for(let j=0;j<last;j++)X[j]^=(X[j]>>>1)|(X[j+1]<<31);
   X[last]=((X[last]^(X[last]>>>1))&0x7fffffff)|(hi<<31);
  }
 }
 return {M,depth,lastPrime,best}
}
const checks=[{"M":32768,"depth":1048576,"lastPrime":18474371,"best":[[36387,18280,3],[31810,18280,3],[27235,11160,3],[22691,18280,3],[18111,26377,3],[13554,10665,3],[9003,3277,3],[4461,1160,3]]},{"M":32768,"depth":8388608,"lastPrime":151420231,"best":[[36451,9813,3],[31829,17524,3],[27244,9813,3],[22646,9813,3],[18027,9813,3],[13498,9813,3],[9001,8706,3],[4448,8706,3]]}];
const got=[cert(32768,1048576,21000000),cert(32768,8388608,155000000)];
if(JSON.stringify(got)!==JSON.stringify(checks))throw Error("shifted certificate");
console.log(got);
```

## High-phase cross-check

```js
function supports(q,h){
 const full=(1<<h)-1;let g=new Map([[full,0]]);
 for(let b=1;b<=q+h-1;b*=2){
  let a=0;for(let j=0;j<h;j++)if((q+j)&b)a|=1<<j;
  for(const [s,v] of [...g]){let k=s&a,n=v+b;if(n<(g.get(k)??Infinity))g.set(k,n);}
 }
 g.delete(0);return g;
}
function weight(q,h,R){
 const g=supports(q,h),d=Array(1<<h).fill(Infinity);d[0]=0;
 for(let i=0;i<h;i++)for(let x=0;x<d.length;x++)for(let [s,v] of g)d[x^s]=Math.min(d[x^s],d[x]+(v>=R?1:0));
 return d;
}
let trials=0;
for(let h=2;h<=8;h++){
 let P=1;while(P<h)P*=2;
 for(let q=0;q<1024;q++){
  let r=q%(2*P);const a=supports(q,h),b=supports(r,h);
  if(a.size!==b.size||[...a].some(([x,n])=>!b.has(x)||b.get(x)>n))throw Error("support");
  if(q<64)for(let T=0;T<=3*P;T++){
   const W=weight(q,h,T),V=weight(r,h,T);if(W.some((w,i)=>w<V[i]))throw Error("cost");
   trials++;
  }
 }
}
console.log(trials);
```
