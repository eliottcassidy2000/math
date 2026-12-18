# The two mandatory mask products collide on actual consecutive-prime windows

Take the 26 half-gaps of each consecutive-prime window below and use their parities as mask bits. The first gap has index i=0, at the small-factor end of the two **full-guard** reads with factors 4i+2 and 4i+4.

```
Start 204437, end 204781:
1,2,9,10,3,11,1,3,2,18,3,10,2,6,1,6,5,9,13,6,14,6,7,8,1,15

Start 15170653, end 15170993:
5,4,11,3,6,1,12,26,1,6,3,6,11,3,9,10,15,2,3,1,6,8,3,4,3,8
```

The masks are the distinct integers 55002357 and 21853485 when bit i has weight 2^i. Both product pairs equal exactly
```
4628492031983339520000, 19403075757570785280000.
```
Their **unsigned integer half-gap** left-edge traces begin (1,1,6,0) and (5,1,6,5). Thus the first two positive-depth unsigned readings agree, not just their parities. First zero occurs at depth 3 versus 5, and the final unsigned half-gap apices are 1 and 0. The binary traces also agree through depth 2 and split at depth 3. The old depth-zero half-gap and total span are not equal; this does not claim an alias with those additional reads, with arbitrary guards, or for the Gilbreath wall starting at 2. Nor does it decide the specific 21-receipt bank.

This realizes the type of obstruction seen in the [synthetic boundary collision](https://github.com/eliottcassidy2000/math/blob/e8847c7d129d9f3cb0c5506662ddca5158661ffd/research/gilbreath-mandatory-address-first-unsigned-boundary-collision.md), but on different masks. It retains the full exact integer product pair, unlike a search that only compares modular fingerprints. The fingerprints were used to locate candidates, not verify them. The direct replay below performs trial division from each start until 27 consecutive primes are collected, then checks the exact products and unsigned readout.

```js
function prime(n){
 if(n<2)return false;
 for(let d=2;d*d<=n;d++)if(n%d===0)return false;
 return true;
}
function edge(x){
 const h=[];
 while(x.length){h.push(x[0]);x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));}
 return h;
}
function window(start){
 if(!prime(start))throw Error("not a prime start");
 const P=[start];for(let n=start+2;P.length<27;n+=2)if(prime(n))P.push(n);
 const h=P.slice(1).map((v,i)=>(v-P[i])/2), a=h.map(x=>x%2);
 return {end:P.at(-1),mask:a.reduce((s,x,i)=>s+x*2**i,0),
  prod:[2,4].map(r=>a.reduce((p,x,i)=>p*(x?BigInt(4*i+r):1n),1n)),e:edge(h), f:edge(a)};
}
const A=window(204437), B=window(15170653);
if(A.end!==204781||B.end!==15170993||A.mask!==55002357||B.mask!==21853485)throw Error("windows");
if(A.prod.join()!==B.prod.join()||A.prod.join()!=="4628492031983339520000,19403075757570785280000")throw Error("products");
if(A.e.slice(0,4).join()!=="1,1,6,0"||B.e.slice(0,4).join()!=="5,1,6,5")throw Error("early heights");
if(A.e.indexOf(0)!==3||B.e.indexOf(0)!==5||A.e.at(-1)!==1||B.e.at(-1)!==0)throw Error("first zero/apex");
if(A.f.slice(0,3).join()!==B.f.slice(0,3).join()||A.f[3]===B.f[3])throw Error("binary height");
```
