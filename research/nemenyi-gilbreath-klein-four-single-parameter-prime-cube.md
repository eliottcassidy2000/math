# A common prime-parameter lift of the span-21 Klein-four table

The [terminal-unread rank-four seam](https://github.com/eliottcassidy2000/math/blob/a7d4517f8e328525965fad71ecbf7c6da8fed615/research/nemenyi-gilbreath-hidden-terminal-klein-four-seam.md) has sixteen tapes carrying the four labels L[i XOR j]. Four physical switches choose one offset from each pair (6,10), (12,16), (30,34), (36,40). With history 3343 all sixteen tapes share a sixteen-point envelope on the physical interval [-26,42], and each retains twelve points. This extends the [common-parameter checkerboard](https://github.com/eliottcassidy2000/math/blob/bfa96556df5e5f5fc9c97b8abbb832aa0c479d46/research/lagrange-gilbreath-checkerboard-single-parameter-prime-rectangle.md) to a four-dimensional cube whose readout is the Klein-four group law rather than a scalar XOR.

**Result.** There is one admissible tuple of **192 distinct linear forms** such that simultaneous primality at one integer parameter realizes every one of the sixteen tapes as a block of consecutive primes, at different roots. Every candidate excluded from every block is forced composite for sufficiently large parameters. No actual prime occurrence is claimed.

## Guard and translation

Fix the root to 997 mod 1155 and make it odd. Among the odd points in the interval that survive these base tests, the envelope excludes just offset **−8**; its common guard is 13 with root phase 8. Let the four variable guards, in physical-pair order, be **19,17,23,29**. For a pair (a,b), impose root phase −b when a is retained, and −a when b is retained. At each guard the unused offset is divisible, while no point of the remaining envelope is in that residue class. This is a five-prime bank shared as a menu, not as one phase vector.

Let M be the product of all primes at most 192. At non-guard primes through 192 use a constant phase avoiding the common envelope, which is always possible. The guards for switches make the phase vector additive in their four Boolean coordinates. CRT produces a base root R and a shift D_j for each coordinate; D_j is zero at all primes dividing M except the j-th guard. Enlarge the shifts by multiples of M to make the sixteen physical blocks disjoint. The roots are
```
M t + R + b_1 D_1 + b_2 D_2 + b_3 D_3 + b_4 D_4.
```
Each block has exactly its twelve retained forms surviving the tests. At a prime dividing M the entire tuple misses 0; at any other prime the 192 forms can veto at most 192 parameter classes. The tuple is therefore admissible, and Dickson gives the conditional lift.

In the architecture with one distinct coordinate prime per switch and a constant prime for the exterior holes, both five additional primes and largest prime 29 are sharp. Four primes are reserved for the four switches. Offset −8 cannot be covered in every corner by just these primes: the two phases of each coordinate prime differ, so choose the bit that avoids −8 at that prime and do so independently at every coordinate. A constant guard is then necessary, and the fifth prime above 11 is 29. No unrestricted minimum diameter or guard architecture is claimed.

```js
const U=[-26,-20,-14,-6,0,6,10,12,16,22,24,30,34,36,40,42],pairs=[[6,10],[12,16],[30,34],[36,40]],q=[19,17,23,29];
const P=Array.from({length:193},(_,p)=>p).filter(p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d));
const mod=(x,p)=>(x%p+p)%p;
const a=P.map(p=>{
 if(p===13)return 8;
 if(q.includes(p))return mod(-pairs[q.indexOf(p)][1],p);
 if(p<=11)return 997%p;
 return Array.from({length:p},(_,x)=>x).find(x=>U.every(y=>mod(x+y,p)));
});
const W=P.reduce((x,p)=>x*BigInt(p),1n), m=(x,p)=>(x%p+p)%p;
function crt(r){
 let z=0n;
 for(let i=0;i<P.length;i++){let p=BigInt(P[i]),v=W/p,k=1n;while(m(k*v,p)!==1n)k++;z+=BigInt(r[i])*k*v;}
 return m(z,W);
}
const root=crt(a)+W,D=[];let used=0n;
for(let j=0;j<4;j++){
 let d=crt(P.map(p=>p===q[j]?pairs[j][1]-pairs[j][0]:0));
 while(d<=used+68n)d+=W;
 D.push(d);used+=d;
}
const V=new Set(), L=new Set();
const off=(w,k=0)=>[k,...Array.from(w,g=>k+=2*+g)];
function read(w){let E=[3,1,0,1],s='';for(let g of w){let x=+g,v=[x];for(let y of E)v.push(x=Math.abs(x-y));s+=v.pop();E=v;}return s;}
for(let mask=0;mask<16;mask++){
 let x=root,b=Array.from({length:4},(_,j)=>mask>>j&1);
 for(let j=0;j<4;j++)if(b[j])x+=D[j];
 const prefix=["335","353","515","533"][2*b[0]+b[1]];
 const suffix=["1333","1351","1513","1531"][2*b[2]+b[3]];
 const A=new Set([...off("3343",-26),...off(prefix+suffix)]);
 if(A.size!==12)throw Error("retained points");
 for(let y=-26;y<=42;y+=2){const z=x+BigInt(y),survives=P.every(p=>z%BigInt(p));
  if(survives!==A.has(y))throw Error("sieve "+[mask,y,survives,A.has(y)]);
  if(survives)V.add(z);
 }
 L.add(read(prefix+suffix));
}
if(V.size!==192||L.size!==4)throw Error("tuple");
console.log({forms:V.size,labels:[...L],guard:q});
```
