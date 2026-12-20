# The 47-wheel omits an irreducible order-eight obstruction before it falls to pairs

Extending the [last pair-blind replay](https://github.com/eliottcassidy2000/math/blob/304145bdb994dcb15ddb40dae2483c5a3bc95519/research/erdos-gilbreath-wheel47-last-pair-blind-row-88.md) by checking every proper admissible sub-support, not just pairs, gives the exact last higher-order layers for the first 262,144 half-gaps. The observations are the usual bands, parities, starting prime 3 and the full odd wheel through 47. Bad means a change in the exact integer row from the true tape.

For a legal local edit support T, let c(T) be its first coalescing row. Let b(T) be the maximum of c(U) over all proper legal sub-supports U, or zero if none exists. The exact interval where T is an inclusion-minimal bad support is [b(T),c(T)) in integer rows. Indeed each tape disagrees until coalescence and can never disagree again. A minimal support is entirely contained in one of the source's independent excursion groups, since a bad group alone would otherwise give a proper bad support.

| Row | Minimal four-site supports | Minimal six-site supports | Minimal eight-site supports |
|---|---:|---:|---:|
| 75 | 3 | 1 | 1 |
| 76–79, each | 4 | 1 | 1 |
| 80 | 4 | 0 | 1 |
| 81–87, each | 2 | 0 | 0 |
| 88 | 1 | 0 | 0 |
| 89 onward | 0 | 0 | 0 |

No higher order occurs in these rows. In particular the third-order choice between independent band tapes and linked ones is not the end of the issue: even an observer testing every legal support of size at most seven can miss a specific admitted eight-site support at depth 80.

The eight sites are [225962,225963,225966,225967,225969,225970,225973,225974], with half-gap changes [−2,+2,−2,+2,+2,−2,−2,+2]. Its minimality interval is rows 72–80; at 80 only cell 225924 changes, from 0 to 2. An independent enumeration of the 256 subsets found precisely 16 admitted subsets, including the empty and full sets. At row 80 none of the other 15 changes any entry. The six-site support is [165009,165010,165011,165012,165018,165019], minimal at rows 68–79.

Independent eight-site replay:

```js
const B=new Uint8Array(4000001),P=[];for(let i=2;i<B.length&&P.length<262146;i++)if(!B[i]){P.push(i);for(let j=i*i;j<B.length;j+=i)B[j]=1;}
const V=[225962,225963,225966,225967,225969,225970,225973,225974],S=[-2,2,-2,2,2,-2,-2,2],Q=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
const g=i=>(P[i+2]-P[i+1])/2,start=V[0]-81,last=V.at(-1)+81,raw=Array.from({length:last-start+1},(_,k)=>g(start+k)),base=raw.slice();for(let t=0;t<80;t++){for(let i=0;i+1<base.length;i++)base[i]=Math.abs(base[i+1]-base[i]);base.pop();}
let legal=0,hot=[];
for(let mask=0;mask<256;mask++){let delta=0,z=raw.slice(),valid=true;for(let i=V[0];i<=V.at(-1);i++){const j=V.indexOf(i);if(j>=0&&((mask>>j)&1)){z[i-start]+=S[j];delta+=2*S[j];}const p=P[i+2]+delta;if(Q.some(q=>p!==q&&p%q===0)){valid=false;break;}}if(!valid||delta)continue;legal++;
for(let t=0;t<80;t++){for(let j=0;j+1<z.length;j++)z[j]=Math.abs(z[j+1]-z[j]);z.pop();}
for(let j=0;j<z.length;j++)if(z[j]!==base[j])hot.push([mask,start+j,base[j],z[j]]);
}
if(!hot.length||hot.some(h=>h[0]!==255))throw Error(JSON.stringify(hot));console.log({legal,hot});
```

The two latest four-site supports are [152541,152542,152547,152548], minimal at rows 78–87, and [225277,225278,225279,225280], minimal at rows 85–88.

## Replay extension

The baseline finds 6,379 groups and 110,284 nonempty choices. Retain its partition, and use the coalescence row accompanying each choice. Introduce `late=Array.from({length:129},()=>({})), top=[]`. In each group initialize `records=[]`; at each `opts.push(v)` append `records.push([v,z.t])`. Before the final group tally execute:

```js
 if(records.some(([v,d])=>d>=76&&v.length>=4)){
 const keys=new Map([...new Set(records.flatMap(([v,d])=>v))].map((v,i)=>[v,1n<<BigInt(i)]));
 const out=records.map(([v,d])=>[v,d,v.reduce((x,j)=>x|keys.get(j),0n)]);
 for(const [v,d,M] of out){
  if(v.length<4||d<76)continue;
  let lower=0;
  for(const [u,c,U] of out)if(c>lower&&u.length<v.length&&(M&U)===U){lower=c;if(lower>=d)break;}
  for(let t=Math.max(75,lower);t<d;t++)late[t][v.length]=(late[t][v.length]??0)+1;
  if((d>86||v.length>=6)&&lower<d)top.push({v,d,lower});
 }
 }

```

All certificates are for this finite linked fixture, not for infinitely many prime prefixes.
