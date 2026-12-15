# The 250-gap return guard follows from two raw endpoints and mod 52

The [250-gap local return computation](https://github.com/eliottcassidy2000/math/blob/9384a29b1197bcf427e8eebbafcd1ccb4e23cde3/research/heraclitus_gilbreath_248_endpoint_checksum_and_250_guard_frontier_20261215.md) has optimum 12 guard cells at base 229 and 11 at base 230. On the relevant 241-prime window, its entire folded strip through depth 235 can take **only two values** if we supply just the two exterior labels 387095953 and 387100933, the ordered raw residue word modulo 52, and exclusion of multiples of 3 and 5. In particular, neither endpoint of the marked gap, any folded height, nor any comparison sign is supplied.

Take positions zero-based, so the marked gap (387096133,387096383) occupies 10–11. Write i,j for changes in these labels in units of 52, and H=250+52(j−i) for the new gap. The exact increasing-lift census is:

| i | j | H | Lifts | Folded strip |
| ---: | ---: | ---: | ---: | --- |
| 0 | -3 | 94 | 48 | cold |
| 0 | -1 | 198 | 48 | cold |
| 0 | 0 | 250 | 24 | actual |
| 3 | -1 | 42 | 336 | cold |
| 3 | 0 | 94 | 168 | cold |
| 4 | 0 | 42 | 168 | cold |

The 768 cold lifts have **one common exact** strip, not merely one above-four profile: every cell is 0 or 2. The 24 other lifts have the exact actual strip. At depth 229 the latter starts with the twelve heights
`0,0,4,2,2,0,10,0,2,2,6,0`; the cold one starts with
`0,0,0,2,2,0,2,0,2,2,2,0`. The remaining included rows are deterministic folds of these two twelve-entry rows. In particular their last delayed-column requirements are (6,4,4,4,1,2) and zero respectively, starting at +224 from the actual right side of the donor. Every optimal guard for the actual word is valid for both possible strips. Conversely the actual lift belongs to the chart, so the family has exactly the same optimum and the same 81/91 optimal profiles as the actual word. This does not cover primes outside the input window.

**One extra read to distinguish the exact actual strip.** The normalized residue i+j mod 5 equals zero exactly on the actual branch. This is the least modulus for any single linear residue read with both branches classified exactly: every linear form modulo 2 or 4 aliases (4,0) with (0,0), and every one modulo 3 aliases (3,0) with (0,0). The invariant needed for the guard verdict costs no extra read. The direct gap threshold H>198 is another exact selector, but is a different read alphabet. In the 24 hot lifts both height-10 cones keep their original apex; the marked donor remains 250. No claim is made that any of the other 791 integer lifts is a window of consecutive primes.

## Replay

```js
function init(){let p=[];for(let x=387095001;x<=387101001;x+=2){let q=3;for(;q*q<=x&&x%q;q+=2){}if(q*q>x)p.push(x);}const a=p.indexOf(387096079),b=p.indexOf(387100793); if(b-a!==230)throw Error("depth");return p.slice(a-5,b+6);}
function choices(p,m,anchors,W){let opts=p.map(()=>[]);const as=[...anchors].sort((a,b)=>a-b);for(let i=0;i<as.length-1;i++){let l=as[i],r=as[i+1];opts[l]=[p[l]];for(let j=l+1;j<r;j++){const x=p[j],mn=p[l]+2*(j-l),mx=p[r]-2*(r-j);for(let y=x+Math.ceil((mn-x)/m)*m;y<=mx;y+=m)if(W.every(q=>y%q))opts[j].push(y);}}opts[p.length-1]=[p.at(-1)];return opts;}
function count(opts){let prev=[1n],xs=opts[0];for(let i=1;i<opts.length;i++){let k=0,run=0n;let next=[];for(let y of opts[i]){while(k<xs.length&&xs[k]<y)run+=prev[k++];next.push(run);}prev=next;xs=opts[i];}return prev.reduce((a,b)=>a+b,0n).toString();}
function fold(x){return x.slice(1).map((z,i)=>Math.abs(z-x[i]));}
const P=init(), n=P.length, o=choices(P,52,[0,n-1],[3,5]);
if(n!==241||P[0]!==387095953||P.at(-1)!==387100933||
   P[10]!==387096133||P[11]!==387096383||count(o)!=="792")throw Error("inputs");
// Prune options without an increasing suffix.
for(let i=n-2;i>=0;i--)o[i]=o[i].filter(x=>x<o[i+1].at(-1));
const R=new Int32Array(n), A=new Int32Array(n-1), got={};
const HOT="0,0,4,2,2,0,10,0,2,2,6,0", COLD="0,0,0,2,2,0,2,0,2,2,2,0";
function visit(k,last){
 if(k<n){for(const x of o[k])if(x>last){R[k]=x;visit(k+1,x);}return;}
 for(let i=0;i<n-1;i++)A[i]=R[i+1]-R[i];
 for(let d=1;d<229;d++)for(let i=0;i<n-d-1;i++)A[i]=Math.abs(A[i+1]-A[i]);
 const row=Array.from(A.slice(0,12)).join(",");
 const i=(R[10]-P[10])/52,j=(R[11]-P[11])/52,H=R[11]-R[10];
 if(row!==(H===250?HOT:COLD)||((i+j)%5===0)!==(H===250))throw Error("fold or checksum");
 const key=[i,j,H];got[key]=(got[key]??0)+1;
}
visit(0,-Infinity);
for(const [i,j,H,c] of [[0,-3,94,48],[0,-1,198,48],[0,0,250,24],[3,-1,42,336],[3,0,94,168],[4,0,42,168]])if(got[[i,j,H]]!==c)throw Error("census");
if(Object.keys(got).length!==6)throw Error("extra fiber");
```
