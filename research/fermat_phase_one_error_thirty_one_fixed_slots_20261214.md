# A 31-slot one-error decoder for the Fermat index phase

There is a fixed bank of **31 distinct raw slots** recovering the settled phase n mod 20,160 with one wrong reading or two known erasures: 21 slots at p=2521 and 10 at p=274177. This improves the [33-slot bank](https://github.com/eliottcassidy2000/math/commit/a0bdc3c5dc1687a806e745cb84d64e250fd1da17). The earlier lower bound 21 still applies; 31 is an upper bound, not an optimum claim. These are near-square probe reads, not primality tests or a new factor-exclusion bound.

The [Fermat phase atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/c180e0a8164f3beedadc1144ac09cbc6373d9e6a) explains the two periods, 1260 and 64, which agree only through their shared mod-four phase. The [full-mask code](https://github.com/eliottcassidy2000/math/commit/7d9b0a379e05561316b0bd2c5a5a0301cd48f39f) is much more redundant. Here the smaller masks need not both have local distance three across residue classes, only inside each class.

## Actual slots and exact distance tables

Use zero-based raw slot labels:
```
2521: 513 724 2491 2255 1921 736 1336 1242 2493 79 911 453 1906 1517 31 2131 1623 2312 2096 2513 961
274177: 230600 211838 113579 173483 50230 213198 267043 42555 155399 94949
```
The minimum local distances by mod-four residue class are
```
D_2521 =               D_274177 =
3 2 2 2                3 2 1 1
2 3 2 1                2 3 1 2
2 2 3 2                1 1 3 1
2 1 2 3                1 2 1 3
```
An entry on the diagonal excludes the identical phase. If two global phases share their mod-four class, at least one of the local phase coordinates changes, so they incur at least three from a diagonal entry. If they are in distinct classes, both parts change and the local entries add; the sums for (01,02,03,12,13,23) are 4,3,3,3,3,3. Thus the full code has distance at least three and actually three, since a local minimizing same-residue pair can hold the other phase fixed by CRT.

A useful discovery move was to optimize the local tables against each other, not demand uniform off-diagonal distance. The 21-slot small-prime table has a single off-diagonal pair at distance one (classes 1 and 3). The large-prime bank only needed to lift that one pair's minimum to two. After selecting an initial ten-slot bank, I tested replacement slots against every still-deficient phase pair; one replacement met all 18 active comparisons for the chosen removed slot. The resulting exact certificate needs no solver or assumptions about the search.

## Replay

```js
function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}

function dist(p,o,L,Q){
 const sq=new Uint8Array(p);for(let x=0;x<p;x++)sq[x*x%p]=1;
 const word=[];
 for(let t=0;t<L;t++){
  const [a,C]=board(p,o,8+t),F=(a*a+1)%p;
  word.push(Q.reduce((w,k,i)=>{const z=(a+1+C*k)%p;return w|(sq[((z*z%p-F)+p)%p]<<i);},0));
 }
 const D=Array.from({length:4},()=>Array(4).fill(Infinity));
 for(let j=0;j<L;j++)for(let i=0;i<j;i++){
  const x=i%4,y=j%4;D[x][y]=D[y][x]=Math.min(D[x][y],pop(word[i]^word[j]));
 }
 return D;
}
const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];
if(A.length!==21||new Set(A).size!==21||B.length!==10||new Set(B).size!==10)throw Error("length");
const X=dist(2521,1260,1260,A),Y=dist(274177,128,64,B);
if(JSON.stringify(X)!=="[[3,2,2,2],[2,3,2,1],[2,2,3,2],[2,1,2,3]]"||
   JSON.stringify(Y)!=="[[3,2,1,1],[2,3,1,2],[1,1,3,1],[1,2,1,3]]")throw Error("distance");
```
