# A packed Gilbreath edge checks both parity seeds through two million

The earlier [prefix-only coalescence cap](https://github.com/eliottcassidy2000/math/blob/46085460f0d3931e62b0bbc987dd20535ac35814/research/gilbreath-prefix-only-maximal-reset-cap-two-million.md) reduces every tested true next gap to seed gap 0 or 2 at shallow depth, but does not determine either seed's final height. The [joint midpoint test](https://github.com/eliottcassidy2000/each-problem/blob/283c1ae9c25f21a83b05c0a66012adcef3420048/gilbreath/one-odd-midpoint-for-two-parity-representatives.md), initially replayed through 200,000, does determine both. Pack the binary tail of the full right edge to run that test through 2,000,000.

## Two exact tail operations

While rolling a true prime prefix, all right-edge interior entries are even and the final apex is odd. Stop on any apex other than 1. Store the even interior entries after dividing by two as a scalar prefix through the last entry >1, followed by binary words.

For a new odd prime, start the half-gap carry x at (p_new−p_old)/2. For each old interior driver a, emit x and update x←|x−a|. The final emitted interior half-value x gives new apex |2x−1| because the previous apex was 1. Once the remaining drivers and the carry are all binary, the update is x←x XOR a. For each word the entire output is therefore its **exclusive prefix XOR**, combined with the carry. Five doubling shifts compute the 32-bit inclusive prefix; one shift converts it to exclusive prefix, and one outer bit carries between words. Until the carry and remaining drivers are both binary, use exact scalar updates. There is no cutoff assumption about where the binary tail starts.

For the joint midpoint, start with full gap 1. Against the even drivers it stays odd; writing its full value as 2u+1 updates it to |2u+1−2a|. On a binary tail, a=0 leaves u unchanged and a=1 decreases u by one, floored at zero. Thus an entire tail word changes u to max(0,u−popcount(word)). At the last fold against the apex 1 the result is 2u, so success is u=0. The midpoint lies between the gap-0 and gap-2 trajectories: an even center cannot lie strictly between the adjacent even endpoints. At the last fold against 1, a midpoint of 1 is equivalent to both endpoints giving apex 1. This processes the same old marked edge as the actual append, not a separate stochastic model.

## Exact results

Sieve through 2,000,000: **148,933** primes, last **1,999,993**, and 148,932 prefixes ending at odd primes. Every actual apex and both seed apices were 1. The packed run used 346,475,701 binary word steps and 5,232,463 scalar steps. Direct scalar right-edge replay checked 8,817,900 interior cells on early prefixes, including the midpoint at each audited append. The last nonbinary interior half-driver was never past depth 112 in this scan; this is not asserted uniformly. The coalescence cap and the seed value are logically separate finite checks. Neither shows that either condition continues indefinitely.

## Reproduction

```js
const run = (limit,audit=0)=>{const sieve=new Uint8Array(limit+1),P=[];for(let p=2;p<=limit;p++)if(!sieve[p]){P.push(p);for(let q=p*p;q<=limit;q+=p)sieve[q]=1;}
const W=new Uint32Array((P.length+63)>>5), scalar=new Int32Array(P.length+1);
const count=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
const pref=x=>{x^=x<<1;x^=x<<2;x^=x<<4;x^=x<<8;x^=x<<16;return x;};
const updateMid=(u,a)=>u>=a?u-a:a-u-1;
let L=0,hot=-1,midBad=0,apexBad=0,maxHot=-1,maxHotPrime=0,wordOps=0,scalarOps=0,maxMid=0,maxMidPrime=0,litCells=0,old=[3,1];
for(let n=2;n<P.length;n++){
 let x=(P[n]-P[n-1])/2, m=0, nextHot=-1, j=0;
 while(j<L && (j<=hot || x>1)){
   const k=j>>>5,w=W[k],r=Math.min(L-j,32);let p=0;
   for(let b=0;b<r;b++){const i=j+b,a=i<=hot?scalar[i]:(w>>>b)&1;scalar[i]=x;if(x>1)nextHot=i;else p|=x<<b;x=Math.abs(x-a);m=updateMid(m,a);scalarOps++;}
   W[k]=p;j+=r;
 }
 for(;j<L;){const k=j>>>5,b=Math.min(L-j,32),mask=b===32?-1:(1<<b)-1,w=W[k]&mask;
   const v=pref(w);W[k]=((v<<1)^(x?-1:0))&mask;x^=(v>>>(b-1))&1;m=Math.max(0,m-count(w));j+=b;wordOps++;}
 if(m){midBad++;if(m>maxMid){maxMid=m;maxMidPrime=P[n-1];}}
 scalar[L]=x;if(x>1)nextHot=L;const mask=1<<(L&31),k=L>>>5;
 W[k]=(W[k]&~mask)|(x===1?mask:0);L++;hot=nextHot;if(hot>maxHot){maxHot=hot;maxHotPrime=P[n];}
 if(Math.abs(2*x-1)!==1){apexBad++;throw Error("apex"+P[n]);}
 if(audit&&n<=audit){
   let t=P[n],nn=[];for(const a of old){nn.push(t);t=Math.abs(t-a);}nn.push(t);
   let u=1;for(let i=1;i<old.length-1;i++)u=Math.abs(u-old[i]);
   if(u!==2*m+1||nn.at(-1)!==1)throw Error("audit apex "+n);
   for(let i=0;i<L;i++){const act=i<=hot?scalar[i]:(W[i>>>5]>>>(i&31))&1;if(2*act!==nn[i+1])throw Error("audit edge "+n+" "+i);litCells++;}
   old=nn;
 }
}
let m=0;for(let j=0;j<=hot;j++)m=updateMid(m,scalar[j]);for(let j=hot+1;j<L;j++)m=Math.max(0,m-((W[j>>>5]>>>(j&31))&1));if(m){midBad++;if(m>maxMid){maxMid=m;maxMidPrime=P.at(-1);}}
return {primes:P.length,last:P.at(-1),midEndpoints:P.length-1,apexBad,midBad,maxMid,maxMidPrime,maxHot:maxHot+1,maxHotPrime,wordOps,scalarOps,litCells};};
console.log(run(2000000,4200));
```
