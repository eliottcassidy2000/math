# The quartic alias switch has an exact worst waiting clock

Build on the [81 maximal switch settings](https://github.com/eliottcassidy2000/math/blob/deb4b6d11e381fd53c96c1d680450f42717969fa/research/gilbreath-quartic-eight-core-four-conflict-alias-switch.md) and distinguish a certificate using few intercept reads from a prompt return in the physical checkpoint variable. This is about checkpoints j for f(j)=j^4+3j, not an upper bound on arbitrary consecutive-prime runs.

Let D=(0,2,6,8,30,32,36,38), let N=(60,62,66,68,−30,−28,−24,−22), and permit at most one request in each opposite pair. These are maximal settings: exactly the owners not requested are duplicated, using any nonempty set of distinct unused mod-13 digits. For integer intercept b and j define s=b+f(j). A checkpoint is successful when every required offset gives an integer s+d divisible by one of 3,5,7,11,13. For actual compositeness the integers must exceed 13.

The worst cyclic gap between successful j, maximized over intercept b, takes the following exact values. The maximum cyclic gap H means *every H consecutive integer j* include a successful checkpoint and some H−1 consecutive j do not. The numbers in parentheses count settings.
 
| New requests | Worst gap distribution |
|---:|:---|
| 0 | 1155 (1) |
| 1 | 7007 (2), 10010 (2), 12012 (2), 15015 (2) |
| 2 | 10010 (4), 12012 (8), 15015 (12) |
| 3 | 12012 (8), 15015 (24) |
| 4 | 15015 (16) |

Thus the two fastest one-request settings are +62 and −28, not the nearest allowed absolute/span-extension choices. The fastest two-request settings all use one of (+62,−28) and one of (+68,−22). Every four-request setting has an intercept with just **one successful j in the full 15015 cycle**. The average number of successful j over intercepts depends only on request count: 104,82,60,38,16. So the average does not determine the worst waiting guarantee, even for the one-request case.

## Why the replay is exact

For each core-covering shift s mod 15015, record the original owners covered by the first four primes, and all new requests which are covered by any of the five. Filter these shift masks by the setting. For each kept shift s and fixed b, list the actual roots of f(j)=s−b mod 15015, not just a bit saying that a root exists. The root list is nonrepeating across shifts for fixed b. Sort cyclically and take the largest distance between neighbors, including the wrap. One may not collapse b mod 7 and then infer timing from the number of successful roots: even a permutation can re-order their positions. The loop below keeps the full j coordinate and scans all intercepts to avoid that error. The sum over b equals 15015 times the number of kept shifts by counting (b,j) with b+f(j)=s.

For any window of j where all marked integer values exceed 13, a successful checkpoint obstructs not only simultaneous primality of the full requested palette but certifies all the tracks composite at once. To use the waiting cap on actual primes, first show that the proposed data include the same marked palette at each consecutive checkpoint. Changing palettes or taking an arbitrary subsequence of j evades this particular inference.

```js
const run=()=>{

const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],Q=15015,m=(x,p)=>(x%p+p)%p;
const S=Array.from({length:Q},(_,s)=>s).filter(s=>D.every(d=>P.some(p=>(s+d)%p===0))).map(s=>{
let a=D.reduce((v,d,i)=>v|(P.slice(0,4).some(p=>(s+d)%p===0)?1<<i:0),0);
let b=N.reduce((v,d,i)=>v|(P.some(p=>(s+d)%p===0)?1<<i:0),0);
return [s,a,b];
});
const R=Array.from({length:Q},()=>[]);
for(let j=0;j<Q;j++)R[m(j*j%Q*(j*j%Q)+3*j,Q)].push(j);
let out=[];
for(let E=0;E<256;E++){if((E>>4)&(E&15))continue;let F=255^E;
 const keep=S.filter(([s,a,b])=>(a&F)===F&&(b&E)===E).map(x=>x[0]);
 let H=0,min=Q,arg=[],total=0;
 for(let b=0;b<Q;b++){let J=[];for(let s of keep)for(let j of R[m(s-b,Q)])J.push(j);J.sort((u,v)=>u-v);if(!J.length)throw Error("failure");
 let a=J[0]+Q-J.at(-1),lo=J.at(-1);for(let i=1;i<J.length;i++)if(J[i]-J[i-1]>a){a=J[i]-J[i-1];lo=J[i-1];}
 if(a>H){H=a;arg=[b,lo,J.length];}min=Math.min(min,J.length);total+=J.length;
 }out.push({E,H,min,arg,total,s:keep.length});
}
return out;
};
const ans=run();
if(ans.length!==81)throw Error("setting count");
const pop=x=>x.toString(2).replaceAll("0","").length;
const expected=[
 [[1155,1]],[[7007,2],[10010,2],[12012,2],[15015,2]],
 [[10010,4],[12012,8],[15015,12]],[[12012,8],[15015,24]],[[15015,16]]
];
for(let k=0;k<=4;k++){
 let H=new Map();for(let z of ans.filter(x=>pop(x.E)===k)){
  H.set(z.H,(H.get(z.H)||0)+1);
  if(z.s!==104-22*k||z.total!==15015*z.s)throw Error("mean count");
  if(k===4&&z.min!==1)throw Error("singleton wait");
 }
 if(JSON.stringify([...H].sort((v,w)=>v[0]-w[0]))!==JSON.stringify(expected[k]))throw Error("waiting histogram");
}
```
