# 503 norm-118 lists pass the combined local screens

Start with the [inert-prime Fibonacci sieve](https://github.com/eliottcassidy2000/math/blob/f1c3b7714c3a520e2df926601c6d767b4981d8e0/research/moore57-norm118-inert-prime-fibonacci-residue-screen.md) and extend the prime cutoff to 100,000. Four new odd-valuation masks appear: 14503 at lengths 28,56; 28657 at 23,46; 54833 at 57; 63443 at 34. This leaves 618 of the 659 previous lists. Apply [the dyadic filter](https://github.com/eliottcassidy2000/math/blob/29017c9efc9956ccd96e13b8efe47dc94568653c/research/moore57-norm118-dyadic-hasse-cycle-filter.md) to the very same lists, leaving 504.

Finally perform the same bordered path-minor diagonalization at 3, the exceptional inert prime omitted by the general two-anchor linearization. For normalized units u,v and valuation parities a,b, the 3-adic Hilbert bit is ab+a[v=-1]+b[u=-1] modulo two. This is the tame Hilbert-symbol formula in [Serre, A Course in Arithmetic](https://link.springer.com/book/10.1007/978-1-4684-9884-4). The bordered determinant is already in the correct squareclass; the Hasse invariant of the bordered identity is trivial. Only one additional list, (6,10,43), fails there. Therefore **503** pass all these tests. No completeness at still larger primes, integral square root, or graph existence is claimed.

```js
function census(){
const p=[1n,7n];for(let i=2;i<=59;i++)p.push(7n*p[i-1]-p[i-2]);
const mod8=x=>Number((x%8n+8n)%8n);
function tag(a){let v=0;while(a%2n===0n){a/=2n;v^=1;}return [v,mod8(a)];}
const mul=(a,b)=>[a[0]^b[0],a[1]*b[1]%8];
function hil(a,b){const [x,u]=a,[y,v]=b;return (((u-1)*(v-1)/4+x*(v*v-1)/8+y*(u*u-1)/8)%2+2)%2;}
const append=(r,t)=>[mul(r[0],t),r[1]^hil(r[0],t)]; const blocks={};
for(let l=3;l<=59;l++){
const d=p[l]-p[l-2]-2n;
let z=[[0,1],0];for(let i=1;i<l;i++)z=append(z,mul(tag(p[i]),tag(p[i-1])));z=append(z,mul(tag(d),tag(p[l-1])));blocks[l]=z;
}
const F=[0n,1n];
for(let i=2;i<=118;i++)F[i]=F[i-1]+F[i-2];
let V=Array(60).fill(0n), idx=0n;
function prime(p){for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true}
for(let p=7;p<100000;p++)if([2,3].includes(p%5)&&prime(p)){
 const q=BigInt(p), L=[];
 for(let l=3;l<=59;l++){
  let f=F[2*l],odd=0;
  while(f%q===0n){f/=q;odd^=1;}
  if(odd)L.push(l);
 }
 if(L.length){for(let l of L)V[l]|=1n<<idx;idx++;}
}

const p3=3n;function tag3(a){let v=0;while(a%p3===0n){a/=p3;v^=1;}return [v,Number((a%p3+p3)%p3)];}
const mul3=(a,b)=>[a[0]^b[0],a[1]*b[1]%3];
function hil3(a,b){return (a[0]*b[0]+a[0]*(b[1]===2)+b[0]*(a[1]===2))%2;}
const append3=(r,t)=>[mul3(r[0],t),r[1]^hil3(r[0],t)]; const blocks3={};
for(let l=3;l<=59;l++){let z=[[0,1],0];for(let i=1;i<l;i++)z=append3(z,mul3(tag3(p[i]),tag3(p[i-1])));z=append3(z,mul3(tag3(p[l]-p[l-2]-2n),tag3(p[l-1])));blocks3[l]=z;}
const n=[0,0,0,0,0,0,0],types=[],bad=[];function scan(left,min,c,u,r,w,rs,bits){
if(!left){if(!(c%2))return;n[0]++;let s=append(r,tag(-320n));if(s[0].join()!=tag(-1n).join())throw Error("det");const sq5=u===1||u===4;if(sq5)n[1]++;if(s[1]===0)n[2]++;else if(bad.length<10)bad.push(w);if(sq5&&s[1]===0)n[3]++;const t=append3(rs,tag3(-320n));if(t[0].join()!=tag3(-1n).join())throw Error('det3');if(sq5&&!bits){n[4]++;if(!s[1]){n[5]++;if(!t[1])n[6]++;else types.push(w);}}return;}
for(let l=min;l<=left;l++){let u5=l;while(u5%5===0)u5/=5;let d=blocks[l];scan(left-l,l,c+1,u*u5%5,[mul(r[0],d[0]),r[1]^d[1]^hil(r[0],d[0])],[...w,l],[mul3(rs[0],blocks3[l][0]),rs[1]^blocks3[l][1]^hil3(rs[0],blocks3[l][0])],bits^V[l]);}
}scan(59,3,0,1,[[0,1],0],[],[[0,1],0],0n);return {n,types};
}
const r=census();
if(String(r.n)!=="14647,7328,7557,3809,618,504,503"||String(r.types)!=="6,10,43")throw Error("census");
```
