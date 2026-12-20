# Row 110 from paired sums: 4,680 raw magnitudes can stay unread

For the same 262,144 consecutive-prime half-gaps starting at 3 and ending at 3,681,151 as in [the backward-quota certificate](https://github.com/eliottcassidy2000/math/blob/8b2d7a1bd8cea9e1744d3b7b4ed0655457a0d5b7/research/heraclitus-gilbreath-backward-wall-quotas-optimal-sparse-reads.md), replace 2,340 disjoint pairs of exact adjacent gaps by **one exact pair sum and the gap parity tape**. All 4,680 individual magnitudes in those pairs remain unread in this observation model. The supplied packet has 257,464 individual exact gaps and 2,340 exact sums. Measuring a pair sum requires only the two outer prime positions; its midpoint need not be located exactly. Parity of one gap of the pair determines the other from the sum.

**Certified over all completions.** Retain positive integer half-gaps, and keep all unmarked gaps exact. Every completion meets the leading-wall test through depth 110; at depth 110 all odd-indexed sites are binary and all even-indexed sites are at most 2. By Pascal XOR every completion has exactly the same depth-110 parity as the canonical completion, so the binary lane is exact. The cited backward quota accepts these data and yields a binary row by 128. The normalized leading wall up to that point also stays binary. No primality or prime adjacency is assumed for the alternative completions. This is finite certification, not renewal beyond this prefix.

**Proof.** For a marked pair at i and i+1, its possible influence at row t is confined to output indices from i−t through i+1, clipped to the row. Because consecutive pair starts differ by at least 112, any cone of depth at most 110 meets at most one marked pair. Use a canonical completion taking the smallest positive left gap of its prescribed parity and put the remainder on the right. For each marked pair, enumerate all positive parity-compatible redistributions of its observed sum and replay only that pair’s cone. Test the common cap and lane at depth 110 and any leading site the replay reaches at earlier times. These tests cover arbitrary simultaneous changes, not just single-pair changes with no justification for composition. All 2,340 marked pairs admit at least two redistributions, so the model contains at least 2^2340 distinct tapes. The exact tape was used to discover the position bank; verification below uses only the coarse packet once generated. This is not a claim that a general online observer can discover the same position bank without exact data.

## Exact replay
Zero-based raw indices. The small exception list encodes the fixed position bank; all other strides are 112. The sieve is a fixture generator, after which the marked magnitudes are overwritten before any certificate computation. The last replay checks a canonical instance through 128; the uniform tail through 128 follows from the linked backward quota, since its input cap and entire parity tape are identical.

```js
function verify(){
const N=262144,D=110, F=new Uint8Array(3700000),p=[];
for(let i=3;p.length<=N;i+=2)if(!F[i]){p.push(i);for(let j=i*i;j<F.length;j+=2*i)F[j]=1;}
const raw=Int16Array.from(p.slice(1),(v,i)=>(v-p[i])/2), R=[raw]; const adj=new Map([[9,113],[12,113],[21,115],[51,113],[61,113],[129,113],[143,113],[179,113],[204,113],[285,113],[316,113],[331,113],[341,113],[357,113],[408,113],[443,114],[480,114],[563,113],[613,113],[690,114],[693,113],[722,113],[723,113],[821,113],[846,113],[858,114],[1015,113],[1032,113],[1072,113],[1073,113],[1147,113],[1171,113],[1174,113],[1237,113],[1274,114],[1336,120],[1372,113],[1394,113],[1467,115],[1497,114],[1503,113],[1521,113],[1603,113],[1606,113],[1662,113],[1671,113],[1697,113],[1703,114],[1705,113],[1748,113],[1751,113],[1825,113],[1892,113],[1913,113],[1967,113],[1970,113],[1987,113],[2044,113],[2060,113],[2254,113],[2286,113]]);const pairs=[6];for(let k=1;k<2340;k++)pairs.push(pairs[k-1]+(adj.get(k)??112));const bank=pairs.map(i=>[i,raw[i]+raw[i+1],raw[i]&1,raw[i+1]&1]);for(const [i,s,a,b] of bank){raw[i]=2-a;raw[i+1]=s-raw[i];}
for(let t=1;t<=D;t++)R.push(R[t-1].slice(1).map((v,i)=>Math.abs(v-R[t-1][i])));
const lane=R[D].some((v,i)=>i%2===0&&v>1)?1:0;
const height=(i,v)=>v>(i%2===lane?1:2);
if(R[D].some((v,i)=>height(i,v))||R.some(r=>r[0]>1))throw Error("baseline");
const a=new Int16Array(D+4),b=new Int16Array(D+4);
function test(i,x,y){
 let A=a,B=b,lo=i,hi=i+1;A[0]=x;A[1]=y;
 for(let t=1;t<=D;t++){
  const r=R[t-1], l=Math.max(0,lo-1), h=Math.min(hi,r.length-2);
  for(let j=l;j<=h;j++){
   const u=j<lo?r[j]:A[j-lo],v=j+1>hi?r[j+1]:A[j+1-lo];
   const z=Math.abs(u-v);B[j-l]=z;
   if((j===0&&z>1)||(t===D&&height(j,z)))return false;
  }
  let prev=A;A=B;B=prev;lo=l;hi=h;
 } return true;
}

for(let z=0;z<bank.length;z++){
 const [i,s,a,b]=bank[z];if(z&&i-bank[z-1][0]<D+2)throw Error("spacing");
 for(let x=2-a;x<=s-(2-b);x+=2)if(!test(i,x,s-x))throw Error([i,x]);
}
let row=R[D];const sums=[];
for(let t=D;t<=128;t++){
 if(row[0]>1)throw Error("wall");
 if(t===128&&row.some(v=>v>1))throw Error("binary");
 row=row.slice(1).map((v,i)=>Math.abs(v-row[i]));
}
return [p.at(-1),bank.length,lane];}
const got=verify();
if(got.join()!=="3681151,2340,1")throw Error(got);
```

**Next test.** Replace the uniform 112-spacing by exact early cone extinction to combine denser noninteracting pair sums, or replace disjointness by exact grouped replay on adjacent pair sums. Measure which bound remains after allowing nearby pairs to interact.
