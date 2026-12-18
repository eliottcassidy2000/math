# The cap-153 high plateau has a sharp 74-gap ceiling on the five-prime wheel

The [former 28-gap cyclic height pair](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-two-height-folded-wheel-first-28-cycle.md) produces a 57-gap finite walk after adding 13. It is not the worst pair. Across **all** high depth-two plateaux of half-gap cap 153, with second difference at least 153/2, the exact maximum on the 3·5·7·11·13 wheel is **74 half-gaps**. It is attained by first-row heights **3 and 90** (second difference 87). Another pair, 3 and 87, reaches 67. This is an upper bound for actual starts above 13, not a claim that the witness occurs in primes.

## Two exact graph passes

The first row alternates a and b=a+c because two successive moves of size c with the same sign would exceed the allowed range. Use the [folded graph](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-two-height-folded-wheel-first-28-cycle.md): a gap with a b-neighbor belongs to either the lower strip x or upper strip x+b, with 1≤x≤H−b. An a-move cannot cross between those strips: their separation is 2b+1−H>a. Fold one a-move followed by one b-move into a directed edge. It reads two half-gaps in the same strip, checks both prime endpoint residues, and flips strip.

If an original tape has at least 57 half-gaps, choose its first a-edge preceded by a b-edge. Its start is at index 1 or 2. Take full two-edge steps as long as they fit. Each used vertex has a b-neighbor, so it belongs to a folded strip. There are at least floor((57−3)/2)=27 folded edges. Thus we may use the smaller wheel through 11 to eliminate every pair without a cycle or a 27-step folded path. The test harmlessly enlarges the range to H=min(153,2c) at each c, so no original parameter is omitted. On the ten remaining pairs, use the uncompressed two-phase graph and add 13, retaining first and last gaps exactly.

| a | c | Longest folded path through 11 (or cycle) | Longest full tape through 13 |
|---:|---:|---:|---:|
| 6 | 45 | 28 | 36 |
| 15 | 54 | 27 | 32 |
| 15 | 57 | 28 | 39 |
| 6 | 63 | 29 | 36 |
| 3 | 72 | 35 | 56 |
| 15 | 78 | 38 | 47 |
| 15 | 81 | cycle | 57 |
| 3 | 84 | 33 | 67 |
| 3 | 87 | 40 | 74 |
| 3 | 90 | 35 | 52 |

All pairs off the shortlist have at most 56 half-gaps. For the winning pair the replay builds a 74-gap witness starting at residue 7288 modulo 15015, with span 12750 in prime units. Its endpoints already cover every residue modulo 17, 19, 23, 37, so this particular extremal word cannot occur at actual starts above those primes. Other extremal words have not been ruled out here.

## Exact replay

```js
function shortlist(C,W,threshold){
 const gcd=(x,y)=>y?gcd(y,x%y):x;
 const A=Array.from({length:W},(_,r)=>r).filter(r=>gcd(r,W)===1), q=A.length;
 const I=new Int32Array(W).fill(-1);A.forEach((r,i)=>I[r]=i);
 const mods=Array.from({length:2*C+1},(_,g)=>Int32Array.from(A,r=>I[(r+2*g)%W]));
 const seen=new Uint8Array(2*C*q),len=new Int32Array(2*C*q);
 let picks=[];
 for(let c=1;c<C;c++)for(let a=0,H=Math.min(C,2*c),b=a+c;2*a<c&&b<H;a++,b++){
 const L=H-b;if(a&&a>=L)continue;
 seen.fill(0,0,2*L*q);let best=0;
 function visit(i){
  if(seen[i]===1)return -1;if(seen[i]===2)return len[i];
  seen[i]=1;
  const k=Math.floor(i/q),s=k>=L?1:0,x=k-s*L+1,r= i%q;
  const first=mods[x+s*b][r];let z=0;
  if(first>=0)for(let sign=-1;sign<=1;sign+=2){if(a===0&&sign>0)break;const y=x+sign*a;if(y<1||y>L)continue;
   const last=mods[y+s*b][first];if(last<0)continue;
   const j=((1-s)*L+y-1)*q+last,v=visit(j);if(v<0)return -1;
   if(1+v>z)z=1+v;
  }
  seen[i]=2;return len[i]=z;
 }
 for(let i=0;i<2*L*q;i++){const z=visit(i);if(z<0){best=-1;break;}if(z>best)best=z;}
 if(best<0||best>=threshold)picks.push({a,c,H,best});
 }
 return picks;
}
function solve(W,C,a,c){
 const gcd=(x,y)=>y?gcd(y,x%y):x;
 const R=Array.from({length:W},(_,r)=>r).filter(r=>gcd(r,W)===1), q=R.length;
 const I=new Int32Array(W).fill(-1);R.forEach((r,i)=>I[r]=i);
 const shift=Array.from({length:C+1},(_,g)=>R.map(r=>I[(r+2*g)%W]));
 const seen=new Uint8Array(2*C*q), val=new Int32Array(2*C*q), nxt=new Int32Array(2*C*q);
 let best=0, result=null;
 function decode(j){const v=Math.floor(j/q);return [1+(v>>1),v&1,R[j%q]]}
 {const H=Math.min(C,2*c);
 let n=2*H*q;seen.fill(0,0,n);
 function visit(i){
  if(seen[i]===1)return -1;
  if(seen[i]===2)return val[i];
  seen[i]=1;nxt[i]=-1;
  const b=Math.floor(i/q), t=b&1,g=1+(b>>1), r=shift[g][i%q],d=a+t*c;
  let z=r<0?0:1;
  if(r>=0)for(let sg=-1;sg<=1;sg+=2){const k=g+sg*d;if(k<1||k>H)continue;
   const j=(2*(k-1)+1-t)*q+r,v=visit(j);if(v<0)return -1;
   if(1+v>z){z=1+v;nxt[i]=j;}
  }
  seen[i]=2;return val[i]=z;
 }
 for(let i=0;i<n;i++){const z=visit(i);if(z<0)return {infinite:true,a,c};
 if(z>best){best=z;let tape=[];for(let j=i,steps=0;steps<z;steps++,j=nxt[j])tape.push(decode(j));result={a,c,tape};}}
 }
 return {best,...result};
}
const pairs=shortlist(153,1155,27);
if(pairs.map(x=>x.a+":"+x.c).join()!=="6:45,15:54,15:57,6:63,3:72,15:78,15:81,3:84,3:87,3:90")throw Error('folded shortlist');
const report=pairs.map(x=>solve(15015,x.H,x.a,x.c));
if(report.map(x=>x.best).join()!=="36,32,39,36,56,47,57,67,74,52")throw Error('full cutoff');
const t=report[8].tape, ends=[t[0][2]];for(const [g] of t)ends.push(ends.at(-1)+2*g);
if(ends.at(-1)-ends[0]!==12750 || [3,5,7,11,13].some(p=>ends.some(e=>e%p===0)))throw Error('witness');
console.log(t.map(x=>x[0]));
```

A longer finite walk need not come from the height pair with the earliest periodic orbit. The distinction concerns this local plateau shape, not the leading Gilbreath boundary.
