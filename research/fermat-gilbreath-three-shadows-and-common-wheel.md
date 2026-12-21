# Three selected shadows and a common wheel still lose literal height

Combine [Hadamard's trade](https://github.com/eliottcassidy2000/math/blob/9a5ff6117bf383d8d777ddf667b5f64633204574/research/hadamard-gilbreath-three-shadow-integral-trades.md) with [the common-wheel selector](https://github.com/eliottcassidy2000/math/blob/227c9dfa1d8433ba51d07fee457d6fc45c2bc7f0/research/fermat-gilbreath-one-bit-same-wheel-shore-collision.md). At each of the three possible drift residues mod 3 the union of Hadamard's two original unit tapes exhausts the wheel. A different six-cell trade avoids that obstruction.

Write the half-offset x_i=4i+a_i=5i+2−b_i.

| Start | a | b | Prime offsets | Literal third row |
|---|---|---|---|---|
| 20035627 | 0,1,4,3,5 | 2,2,0,2,1 | 0,10,24,30,42 | 01 |
| 13909507 | 0,1,3,5,4 | 2,2,1,0,2 | 0,10,22,34,40 | 11 |

The two selected shore histograms agree, as does the marked diagonal a_i+b_i=i+2. The cubic mark sum binom(a,2)b is 16 versus 15. The starts differ by 12·510510, so residues agree at every compared position through prime 17. The last selected offsets are not equal.

```js
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const T=[[20035627,[0,1,4,3,5],"01",16],[13909507,[0,1,3,5,4],"11",15]];
let hist;
for(const [P,a,y,J] of T){
 const b=a.map((x,i)=>i+2-x), O=a.map((x,i)=>2*(4*i+x));
 for(let d=0;d<=O.at(-1);d++)if(prime(P+d)!==O.includes(d))throw Error("adjacency");
 if(D(D(D(a))).join("")!==y)throw Error("row");
 if(a.reduce((n,x,i)=>n+x*(x-1)/2*b[i],0)!==J)throw Error("cubic");
 const h=JSON.stringify([a,b].map(z=>z.slice().sort((x,y)=>x-y)));
 if(hist&&hist!==h)throw Error("histogram"); hist=h;
}
if((T[0][0]-T[1][0])%510510)throw Error("wheel");
```

The eight-site union has respectively 1,2,3,6 residues mod 2,3,5,7, and is automatically admissible at larger primes. The separate guard CRT argument in the selector note thus applies here for any finite common wheel conditional on Dickson. No unconditional infinite or leading-wall conclusion follows.
