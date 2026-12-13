# The last height two and an 8,192-row certificate on a prime prefix

The [first sustained-driver witness](https://github.com/eliottcassidy2000/math/blob/666e1efd39f96e2cd902861a7c6817f435af6bd2/research/gilbreath_span_78_sustained_driver_and_finite_left_reach_20261213.md) finds the prefix from prime 3 to just before the column labeled 11,649,731 all binary at row 146. The [two-column marking in the span comparison](https://github.com/eliottcassidy2000/math/blob/e0014afcb042d00aeeddb411351165200eefc070/research/hardy_gilbreath_fourth_span_prime_transport_comparison_20261213.md) is essential: a gap *ending* at a reset start and one *starting* there have different drivers. Here are the last surviving heights, a longer certificate, and an occurrence census distinguishing those two anchors.

All heights below use ordinary adjacent absolute differences of successive half-gaps beginning at 3, with the column labeled by its starting prime. The fixed prefix has 766,532 columns; its last column starts at 11,649,713.

## Last survivor and source

Rows 143, 144, 145, 146 have respectively 6, 1, 1, 0 cells of height at least two in the fixed prefix. The unique height two on row 144 is at 11,113,777 (zero-based index 733,576); on row 145 it is at the preceding prime 11,113,741 (index 733,575). In that local neighborhood, starting at 11,113,741, the successive six-cell words are:
```
row 143: 002333
row 144: 021000
row 145: 211001
row 146: 101011
```
Thus the last two is erased when it meets a one, not by the removal of its entire geometric cone.

Its row-145 input primes end at 11,116,219, well before either reset anchor at 11,649,713 or 11,649,731. Following the larger parent backward never has a tie for a positive descendant. This particular path changes direction three times and reaches the half-gap 77 at 11,113,933→11,114,087. Its exact summed sibling toll is 75, so height 77−75=2. There are **two** maximal half-gaps of 77 in the fixed prefix, starting at 4,652,353 and 11,113,933. Thus maximum top height alone does not name the last survivor. The [Young-diagram charge ledger](https://github.com/eliottcassidy2000/abstract-structures/commit/fc27888cfd3a9328609eedf1a18658a537656d54) supplies the local identity; this trace identifies which actual path pays those charges.

## Boundary-only certificate through row 8,192

If an initial row is binary throughout a prefix, only the rightmost column can invalidate closure when extending by a row. More precisely, if the prefix ending at column j is binary at time t0 and column j remains binary from t0 through T, induction gives that the entire fixed prefix stays binary through T: for every earlier column, both parents are still inside the prefix. No external assumption on columns to the right is needed beyond the explicitly checked trajectory of j.

Sieve the small right neighborhood through 11,783,171. Columns 11,649,713 and 11,649,731 have no height above one from row 146 through row 8,192, with respectively 4,009 and 4,062 ones in that interval. The first column is the one needed for closure, so the whole fixed 766,532-column prefix is binary in **every** row 146 through 8,192. The longer check uses an O(T²) local cone independent of the width of the already-binary prefix. It does not conclude that the original packet cooled the whole prefix, nor that the boundary is binary on any untested row.

## All occurrences of five marked reset shapes in the same range

For each selected five-gap raw shape, count occurrences starting at a prime at most 11,649,731, and replay separately at its marked start and at the preceding prime. Record the first nonbinary row on or after row 5. This is a census of these **five shapes**, not all shortest or wheel-admissible shapes.

| Raw gaps | Count | Longest initial binary run reaches first bad row at preceding column | Likewise at starting column |
|---|---:|---:|---:|
| 32,16,8,4,2 | 5 | 9 | 8 |
| 32,16,8,4,6 | 4 | 44 | 25 |
| 32,16,8,4,18 | 1 | >1,023 | >1,023 |
| 32,16,8,12,10 | 1 | 12 | 11 |
| 32,16,8,12,18 | 1 | 15 | 14 |

The best span-66 example in this range starts at 5,126,291; its predecessor at 5,126,269 has 27 ones before first failing at row 44. Another occurrence of the *same raw word*, at 2,709,611, has no ones before the predecessor fails at row 6 and the start fails at row 5. This separates actual persistence even at fixed full five-gap word, not merely fixed span. It is a test of subsequent prime context, not an occurrence or density prediction. Compare the [marked submask cooling rule](https://github.com/eliottcassidy2000/abstract-structures/blob/b7c12b0c421f879221a67088377f017bad8fbbe3/abstract-concepts/gilbreath-marked-submask-cooling-transport.md), which needs enough *ones*, and the [disjoint staircase obstruction](https://github.com/eliottcassidy2000/math/blob/75737e0337bc1e75a3572cf2fbacc89be2efc611/research/gilbreath-disjoint-input-staircase-obstruction-and-wall-cuts.md), which is not assumed by this overlapping boundary proof.

## Standalone replays

Global snapshot:
```js
function sieve(N){const z=new Uint8Array(N+1);for(let p=3;p*p<=N;p+=2)if(!z[p])for(let q=p*p;q<=N;q+=2*p)z[q]=1;const P=[];for(let p=3;p<=N;p+=2)if(!z[p])P.push(p);return P;}
const P=sieve(11666059),i=P.indexOf(11649731),x=new Uint16Array(P.length-1);
for(let j=0;j<x.length;j++)x[j]=(P[j+1]-P[j])/2;
const saved={}, rows=[];
for(let t=0;t<=150;t++){let max=0,num=0,last=-1;const pts=[];
 for(let j=0;j<i+1;j++){const a=x[j]; if(a>1){num++;last=j;if(pts.length<32)pts.push([j,P[j],a]);}if(a>max)max=a;}
 rows.push([t,max,num,last,pts]);
 if([64,85,100,120,128,130,140,144,145,146].includes(t))saved[t]=Array.from(x.slice(i-10,i+10));
 if(t<150)for(let j=0;j<i+151-t;j++){const y=x[j]-x[j+1];x[j]=y<0?-y:y;}
}

if(String(rows.slice(143,147).map(x=>x[2]))!=="6,1,1,0")throw Error("late census");
if(rows[145][4][0][1]!==11113741||rows[144][4][0][1]!==11113777)throw Error("late anchors");
```

Prolonged local boundary:
```js
const N=11850000,zz=new Uint8Array(N+1);
for(let p=3;p*p<=N;p+=2)if(!zz[p])for(let q=p*p;q<=N;q+=2*p)zz[q]=1;
const ps=[];for(let p=11649001;p<=N;p+=2)if(!zz[p])ps.push(p);
const k=ps.indexOf(11649731),T=8192,s=ps.slice(k-1,k+T+2),x=Uint16Array.from(s.slice(1),(v,i)=>(v-s[i])/2);
if(x.length!==T+2)throw Error("insufficient right cone");
const state=[{bad:[],ones:0},{bad:[],ones:0}];
for(let t=0;t<=T;t++){
 if(t>=146)for(let j=0;j<2;j++){if(x[j]>1&&state[j].bad.length<16)state[j].bad.push([t,x[j]]);if(x[j]===1)state[j].ones++;}
 for(let j=0;j<x.length-t-1;j++){const z=x[j]-x[j+1];x[j]=z<0?-z:z;}
}
const info={starts:s.slice(0,2),end:s.at(-1),state};

if(state.some(q=>q.bad.length)||String(state.map(q=>q.ones))!=="4009,4062")throw Error("boundary");
```

Short-shape occurrences and two marked drivers:
```js
function sieve(N){const z=new Uint8Array(N+1);for(let p=3;p*p<=N;p+=2)if(!z[p])for(let q=p*p;q<=N;q+=2*p)z[q]=1;const P=[];for(let p=3;p<=N;p+=2)if(!z[p])P.push(p);return P;}
const P=sieve(11783171),i=P.indexOf(11649731),x=new Uint16Array(P.length-1);
for(let j=0;j<x.length;j++)x[j]=(P[j+1]-P[j])/2;

const S=[[32,16,8,4,2],[32,16,8,4,6],[32,16,8,4,18],[32,16,8,12,10],[32,16,8,12,18]];
const results=S.map(()=>[]);
for(let j=1;j<=i;j++)if(x[j]===16&&x[j+1]===8&&x[j+2]===4)for(let h=0;h<S.length;h++)if(S[h].every((v,d)=>v===2*x[j+d])){
 const y=x.slice(j-1,j+1024), non=[null,null],ones=[0,0];
 for(let t=0;t<=1023;t++){
  if(t>=5)for(let b=0;b<2;b++)if(non[b]===null){if(y[b]>1)non[b]=[t,y[b]];else ones[b]+=y[b];}
  if(t<1023)for(let k=0;k<y.length-t-1;k++){const z=y[k]-y[k+1];y[k]=z<0?-z:z;}
 }
 results[h].push({p:P[j],pre:P[j-1],non,ones});
}
const raw=[...x.slice(0,i)].map((h,a)=>[h,P[a]]).filter(z=>z[0]>=70).sort((a,b)=>b[0]-a[0]);

if(String(results.map(s=>s.length))!=="5,4,1,1,1")throw Error("shape census");
console.log(results,raw);
```
