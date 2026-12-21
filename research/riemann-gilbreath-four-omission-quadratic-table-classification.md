# Four quadratic graphs for a four-site failure

A pure four-omission failure has integer multilinear degree at least two by the [deletion-cube lower bound](./hardy-gilbreath-three-omissions-delayed-and-zero-cubic.md). Classify abstract equality cases: h is an integer table on four Boolean sites, h is 0 or 1 off 1111, and h(1111)≥2. Up to relabelling sites the four quadratic tables are:

```
h                                      quadratic support      full height   labelled count
x2*x3+x1*x4                             matching               2              3
1-x3-x4+x2*x3+x1*x4+x3*x4               path P4                2             12
1-x1-x3-x4+x1*x2+x1*x3+x1*x4+x3*x4      triangle + pendant    2             12
1-sum(xi)+sum_{i<j}(xi*xj)              tetrahedral K4         3              1
```

These are literal coefficient support graphs, not an assertion of prime realizability. The tetrahedral table takes heights 1,0,0,1,3 by mask size. All four tables have overflow indicator exactly the degree-four AND.

The integer Möbius transform of each of the 2^15 proper-point assignments, extended temporarily by value zero at the full point, determines whether a quadratic completion exists. All cubic coefficients must vanish, and the single quartic coefficient fixes the last value uniquely. The replay counts all 28 candidate tables. Direct substitution checks the representatives; their orbit sizes 3,12,12,1 already exhaust the candidate counts in the four disjoint signatures.
```js
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const count={};
for(let w=0;w<1<<15;w++){
 const a=Array.from({length:16},(_,x)=>x===15?0:w>>x&1);
 for(let j=0;j<4;j++)for(let x=0;x<16;x++)if(x>>j&1)a[x]-=a[x^(1<<j)];
 if(a.some((v,x)=>pc(x)===3&&v!==0)||a[15]>-2)continue;
 const key=[-a[15],a.filter((v,x)=>pc(x)===2&&v!==0).length].join(",");
 count[key]=(count[key]??0)+1;
}
console.log(count); // { "2,4":12, "3,6":1, "2,2":3, "2,3":12 }
```

## Finite prime comparison

On the first 256 actual prefixes from 3, omit the next prime and choose three more omission ranks among 2..23, then continue through rank 24. Of 394,240 masks, 7,686 fail; in 157 every proper subset remains binary through rank 24. At the first failing endpoint, 154 of those height tables have degree four and three have degree three. None is quadratic. The three cubic examples omit (13,19,31,37), (29,41,53,59), and (61,113,127,131) from prefixes ending at 11,23,59 and first fail at 41,61,137 respectively. This is a finite nonappearance, not a general impossibility.


## Ordered parity carrier filter

[Shannon's universal ordered carrier](./shannon-gilbreath-ordered-omission-cube-exact-universal-rank.md) cuts the 28 labelled quadratic tables down to **10**. All three matchings and the unique tetrahedron survive; just four of twelve path labellings and two of twelve triangle-plus-pendant labellings survive. In particular the rank-14 parity carrier does not prohibit the tetrahedron, unlike the cubic pentagon and octahedron extremizers on five and six sites. The surviving parities can be realized on synthetic integer tapes by the carrier theorem, but the full integer height tables need not be realized.

To replay, extend the census code above with the following basis (indices U encode omitted labels, and vectors are indexed by omission *coefficient*, not height evaluation):
```js
const B=Array(16).fill(0);
function reduce(v){
 for(let j=15;j>=0;j--)if(v>>j&1){if(B[j])v^=B[j];else return v;}
 return v;
}
for(let j=0;j<=4;j++)for(let t=0;t<=4;t++){
 let v=0;
 for(let U=0;U<16;U++){
  const e=t-pop(U>>j),s=4-pop(U);
  if(e>=0&&(e&s)===e)v|=1<<U;
 }
 v=reduce(v);
 if(v)B[31-Math.clz32(v)]=v;
}
```
After computing the full height h=−a[15], set a[15]=0 (the actual quartic height coefficient now vanishes). Keep only the tables with reduce(a.reduce((v,x,j)=>v|((x&1)<<j),0))=0. The surviving fifteen-bit proper-layer masks, in increasing order, are 10381,26753,27328,27343,27808,27823,30737,30856,31697,32177.


## Exact integer-tape realization of the matching type

Use the actual prime prefix through 31, then append the synthetic integer points **35,39,49,55,63,69,83**. Mark 35,39,55,63 for omission, in that order. Every proper omission subset stays binary at every appended bottom. Omitting all four gives successive appended bottoms **0,0,2**. At the common terminal point 83 the full height table in binary-mask order is
```
0,0,0,1,0,0,0,1,0,0,0,1,1,1,1,2
```
so its integer polynomial is exactly x1*x2+x3*x4. This realizes the degree lower bound with actual absolute differences, not only the parity carrier. The append points are not consecutive primes.

```js
const T=[3,5,7,11,13,17,19,23,29,31,35,39,49,55,63,69,83], O=[35,39,55,63];
function bottom(p){
 let a=p.slice(1).map((x,i)=>(x-p[i])/2);
 while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
 return a[0];
}
for(let m=0;m<16;m++){
 const U=T.filter(x=>!O.some((y,j)=>x===y&&(m>>j&1)));
 const trail=U.slice(10).map((_,i)=>bottom(U.slice(0,i+11)));
 const h=+( (m&3)===3 )+ +( (m&12)===12 );
 if(trail.at(-1)!==h||(m<15&&trail.some(x=>x>1))||(m===15&&trail.join()!=="0,0,2"))
   throw Error("integer witness");
}
```
