# No sixty-gap depth-six affine prime tape below 4×10^18

Extend [Gauss's 61-gap exclusion](https://github.com/eliottcassidy2000/math/blob/bd4a2150bf95d9d1e087d5f6561bbbf811e55162/research/gilbreath-affine-no-eight-blocks-through-4e18.md#follow-up-the-exact-upper-bound-improves-to-60). The upper bound is now **59 gaps** in the same marked depth-six affine family, for consecutive-prime tapes whose endpoints all lie below 4×10^18. Use the [published exhaustive gap table](https://sweet.ua.pt/tos/gaps.html#computationalresults) for gap cap 1476. This is not a sharp attainment claim or a result for all prime-gap words.

The 60-gap mask consists of seven full eight-blocks and four more slots. The first seven full blocks give 6|a|≤1472, and for starts above the small-prime screen 30|a by the [mod-3/mod-5 caps](https://github.com/eliottcassidy2000/abstract-structures/blob/81cfcc548fd33ff07e62fdf9d8a204ba8930938e/abstract-concepts/gilbreath-depth-six-affine-drift-gap100-wheel.md). (Here 6|a| denotes six times the absolute drift.) In the partial block, derive the bounds for each initial height from its own phases, as in [Shannon's 76-gap audit](https://github.com/eliottcassidy2000/abstract-structures/blob/8cf486feb5c2caf321d1d5228495921e0c3ef5ad/abstract-concepts/gilbreath-affine-cap1476-no-76-gaps-through-4e18.md).

Exactly 6454 shapes pass the small 3/5/7 residue test and 76 pass all the local wheels (primes through 61 suffice for 61 endpoint slots). For each surviving shape sweep base CRT through 47 and lift scalar starts under the final endpoint ceiling. In total there are **99,647,546** base classes over the 76 shapes. Each has at most seven lift indices. The latest nonzero lift register is eliminated at **263**, for the tape (a,u,v,b)=(−90,1308,1362,232). Small starts ≤1009 are tested from the actual prime list, separately, because an endpoint equal to a wheel prime is not a valid divisibility exclusion.

## Exact replay
```js
const cap=4000000000000000000n,L=60,P=[],C=new Uint8Array(5001);
for(let p=2;p<=5000;p++)if(!C[p]){
 P.push(p);for(let j=p*p;j<=5000;j+=p)C[j]=1;
}
const mod=(x,p)=>(x%p+p)%p;
function good(Z,p){
 const R=new Uint8Array(p).fill(1);for(const z of Z)R[mod(-z,p)]=0;return R;
}
function sieveSmall(b,a,p){
 const T=new Uint8Array(p*p);
 for(let u=0;u<p;u++)for(let v=0;v<p;v++){
  let z=0,Z=[0];
  for(let j=0;j<Math.min(L,8*p-1);j++)Z.push(z+=((b>>(j&7)&1)?v:u)+a*(j>>3));
  T[u*p+v]=+good(Z,p).some(Boolean);
 }
 return T;
}
const masks=Array.from({length:256},(_,b)=>b).filter(b=>[0,1].every(i=>
 [0,2,4,6].reduce((s,j)=>s^((b>>(i+j))&1),0)));
let W=[],first=0;
for(let d=30;6*d<=1472;d+=30)for(const a of [d,-d])for(const b of masks){
 const low=[Infinity,Infinity],high=[-Infinity,-Infinity],small=[3,5,7];
 const T=small.map(p=>sieveSmall(b,a,p));
 for(let j=0;j<L;j++){
  const i=b>>(j&7)&1,x=a*(j>>3);
  low[i]=Math.min(low[i],x);high[i]=Math.max(high[i],x);
 }
 for(let u=2-low[0];u<=1476-high[0];u+=2)
  for(let v=Math.max(u+2,2-low[1]);v<=1476-high[1];v+=2){
   if(!small.every((p,i)=>T[i][mod(u,p)*p+mod(v,p)]))continue;
   first++;let z=0,Z=[0];
   for(let j=0;j<L;j++)Z.push(z+=((b>>(j&7)&1)?v:u)+a*(j>>3));
   if(P.filter(p=>p>=11&&p<=61).every(p=>good(Z,p).some(Boolean)))W.push([a,u,v,b,Z]);
  }
}
if(first!==6454||W.length!==76)throw Error([first,W.length]);
const base=P.filter(p=>p<=47), B=[];let M=1n;
for(const p of base){
 let iv=1;while(iv*Number(M%BigInt(p))%p!==1)iv++;
 B.push([p,BigInt(p),M,iv]);M*=BigInt(p);
}
let count=0,latest=0;
for(const [a,u,v,b,Z] of W){
 const hi=cap-BigInt(Z.at(-1)), G=base.map(p=>Array.from(good(Z,p)).flatMap((x,i)=>x?[i]:[]));
 const tail=P.filter(p=>p>47&&p<=263).map(p=>{
  const pp=BigInt(p),z=Number(M%pp),R=good(Z,p);
  return [p,pp,Array.from({length:p},(_,r)=>{
   let f=0;for(let j=0;j<7;j++)if(R[(r+j*z)%p])f|=1<<j;return f;
  })];
 });
 function rec(i,r){
  if(i<B.length){
   const [p,pp,M0,v]=B[i],s=Number(r%pp);
   for(const g of G[i]){
    const x=r+M0*BigInt(mod((g-s)*v,p));if(x<=hi)rec(i+1,x);
   }
   return;
  }
  count++;
  let f=(1<<(Number((hi-r)/M)+1))-1;
  if(r<=1009n)f&=~1;
  if(!f)return;
  for(const [p,pp,R] of tail){
   f&=R[Number(r%pp)];
   if(!f){latest=Math.max(latest,p);return;}
  }
  throw Error([a,u,v,b,r.toString()]);
 }
 rec(0,0n);
}
if(count!==99647546||latest!==263)throw Error([count,latest]);
for(let i=0;P[i]<=1009;i++){
 const g=Array.from({length:L},(_,j)=>P[i+j+1]-P[i+j]), a=g[8]-g[0];
 if(!a||a%2||g.some(x=>x%2))continue;
 const first=new Set(g.slice(0,8));
 if(first.size!==2)continue;
 const u=Math.min(...first),b=g.slice(0,8).map(x=>+(x!==u));
 if(![0,1].every(i=>(b[i]^b[i+2]^b[i+4]^b[i+6])===1))continue;
 if(g.every((x,j)=>j<8||x-g[j-8]===a))throw Error(P[i]);
}
```
All start arithmetic in the CRT and lift stages is exact. Small starts are the only stage that uses consecutivity rather than merely requiring the marked endpoints to be prime.
