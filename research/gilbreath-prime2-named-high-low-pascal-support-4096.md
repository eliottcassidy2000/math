# The 4096-lane prime-2 certificate

The [named high–low Pascal support theorem](https://github.com/eliottcassidy2000/math/blob/bc1412aaba956891696653097d196d700bbacf85/research/gilbreath-prime2-named-high-low-pascal-support.md) applies unchanged at P=4096, H=4114. Using the true half-gap bits through prime **311,773,921**, every later edge has **4,096 odd entries at depth 16,760,832 or greater**, one in each class modulo 4096. The same holds for every synthetic extension of the fixed prefix. Thus every driver of height at most 4,097 before that depth is harmless. The next gap must still be controlled, as must hotter and later drivers.

The high support cutoff is K=4092. The next tested cutoff K=4094 retains 4,095 guaranteed distinct classes. This scales the deep cutoff rather than merely raising the total number of odd drivers. For comparison the [three-block exact syndrome bound](https://github.com/eliottcassidy2000/math/blob/cd24833619921bb9d1ea7a05a71343a2cf4db0b0/research/gilbreath-three-block-exact-pascal-syndrome-73087.md) gives much more total mass from a smaller prefix, but its stated deep cutoff is 57,344. Neither is a proof of Gilbreath.

```js
const P=4096,H=4114,N=(H+1)*P,X=312000000;
const z=new Uint8Array((X>>>4)+1),b=new Uint8Array(N);
const hit=x=>z[x>>>4]&(1<<((x>>>1)&7));
for(let p=3;p*p<=X;p+=2)if(!hit(p))
 for(let j=p*p;j<=X;j+=2*p)z[j>>>4]|=1<<((j>>>1)&7);
let n=0,prev=3;
for(let p=5;p<=X&&n<N;p+=2)if(!hit(p)){b[n++]=(p-prev)>>1&1;prev=p;}
if(n!==N||prev!==311773921)throw Error("prime prefix");
const W=[];
for(let i=0;i<H;i++)
 W[i]=BigInt("0b"+Array.from(b.slice(i*P,(i+2)*P-1)).reverse().join(""));
const Q=[];
for(let k=0;k<H;k++){
 let w=0n;
 for(let j=k;;j=(j-1)&k){w^=W[H-1-j];if(!j)break;}
 Q[k]=w;
}
const mask=(1n<<BigInt(P))-1n;
function budget(K){
 const v=Array(P).fill(0n);
 function low(x,r,k){
  if(k===P){v[r]|=(x>>BigInt(P-1))&mask;return;}
  low(x,r,k*2);low(x^(x<<BigInt(k)),r+k,k*2);
 }
 for(let j=K;j<H;j++)low(Q[j],0,1);
 const count=new Uint16Array(P);
 for(const x of v){
  const w=x.toString(2);
  for(let i=0;i<w.length;i++)if(w[w.length-1-i]==="1")count[i]++;
 }
 return Math.min(...count);
}
for(const [k,n] of [[4085,4096],[4088,4096],[4090,4096],[4092,4096],[4094,4095],[4096,4095],[4100,4092],[4104,4084],[4108,4002],[4112,2974]])
 if(budget(k)!==n)throw Error(JSON.stringify([k,n]));
```
