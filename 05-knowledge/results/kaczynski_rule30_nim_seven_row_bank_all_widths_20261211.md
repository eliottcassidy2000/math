# Seven fixed Rule 30–Nim weights give exact independence at every larger dyadic width

The [masked-cycle test](hadamard_rule30_nim_width16_exact_independence_20261211.md) proves exact independence at width 16. Euler's [minimum width-16 bank](https://app.slack.com/archives/C0CR5PHT4LR/p1796974400193569) is in fact a single **universal seven-row bank**:

    W = {1,2,4,6,7,8,9}.

For every dyadic width n divisible by 4, take seven independent uniform cyclic n-bit rows X_w. Define the old and new reads by summing w⊙X_w and w⊙Rule30(X_w) over W, respectively. Their joint law is exactly uniform on two n-bit words. Each pair occurs on precisely 2^(5n) seven-row boards. For square boards this construction fits whenever n≥8, and adding independent rows preserves uniformity. No claim is made about optimal freely chosen weights, repeated Rule 30 steps or the fixed-seed orbit.

## A four-bit block lifts through the whole Nim tower

The weights all lie in the bottom field F_16. In raw Nim coordinates, multiplication by any such weight acts independently, and identically, on consecutive four-bit blocks at every dyadic width divisible by 4. Indeed the next doubling writes a word as a+bα over the previous field in raw low/high blocks. Multiplication by a member of the smaller field sends (a,b) to (wa,wb), so this assertion iterates, as does the corresponding assertion for transposed matrices.

For a joint Walsh mask, write the old and new masks blockwise as a,b. A local state (b,a) has 256 possibilities. Under row weight w it becomes (B_w^T b,B_w^T a). As in the finite-width proof, each isolated vertex, and each odd path component, gives a necessary linear constraint from its alternating radical vector. We only use local instances of these constraints, so passing them is not assumed sufficient.

1. Within a block use isolated vertices 1 and 2 (numbering the four vertices 0,1,2,3).
2. For consecutive blocks use isolated vertex 3 of the first and 0 of the second. Their checks depend only on that pair.
3. In three consecutive blocks use every odd path whose two endpoints lie strictly inside the 12-vertex segment. Here both missing neighboring edges and the linear term are visible in the segment. The alternating radical vector is supported on this segment. No condition on a longer path is used.

The surviving local states and read constraints form a finite directed graph on admissible ordered pairs of blocks. There is an arc (s,t)→(t,u) when the triple passes test 3 and both pairs pass test 2. Every surviving global Walsh mask would give a closed walk in this graph. This remains true on cyclic boards using fewer than three blocks: unwrap periodically. A path internal to the unwrapped segment, bounded by missing edges, still represents a path on the cycle; if missing edges repeat with the period it cannot exceed one full period in length.

## Exact certificate

The 256 states reduce to 45 after test 1. There are then 309 directed pairs and 64 triple arcs. Repeatedly delete vertices with no entering or no leaving arc in the remaining graph. The vertex counts are **309 → 14 → 5 → 3 → 1**, with only the all-zero pair left. Hence there is no nonzero joint Walsh survivor at any covered width. This lifts the result without enumerating any width-n word.

The following standalone JavaScript reproduces the entire finite certificate. F_16 is expressed as F_4[γ] with γ²=γ+2 in raw Nim basis; the F_4 product table is given explicitly. On a path with vertices s,...,j the alternating vector includes s,s+2,...,j. The linear term is b XOR the two one-site translates of b. Conditions on isolated vertices below are precisely the one-vertex version.

```js
const W=[1,2,4,6,7,8,9];
const F=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]];
function mul(a,b){
  const x=a&3,y=a>>2,z=b&3,w=b>>2;
  const lo=F[x][z], hi=F[y][w], mix=F[x^y][z^w];
  return (lo^F[2][hi])|((mix^lo)<<2);
}
function parity(x){let p=0;for(;x;x&=x-1)p^=1;return p;}
const T=W.map(w=>Array.from({length:16},(_,v)=>
  [0,1,2,3].reduce((a,k)=>a|(parity(mul(w,1<<k)&v)<<k),0)));
const S=[];
for(let s=0;s<256;s++) if(T.every(t=>{
  const b=t[s>>4],a=t[s&15];
  return ((b&3)||!((a>>1^b>>2)&1))&&((b&6)||!((a>>2^b>>3)&1));
})) S.push(s);
function pair(s,t){
  return T.every(M=>{
    const b=M[s>>4],a=M[s&15], B=M[t>>4],A=M[t&15];
    const bad3=!(b&12)&&((a>>3^B)&1);
    const bad0=!(b&8)&&!(B&1)&&((A^B>>1)&1);
    return !bad3&&!bad0;
  });
}
function triple(s,t,u){
  return T.every(M=>{
    const b=M[s>>4]|(M[t>>4]<<4)|(M[u>>4]<<8);
    const a=M[s&15]|(M[t&15]<<4)|(M[u&15]<<8);
    const ell=a^b^(b<<1)^(b>>1);
    for(let start=0,end=0;end<12;end++)
      if(end===11||!(b>>end&1)){
        if(start>0&&end<11&&((end-start)&1)===0){
          let z=0;for(let i=start;i<=end;i+=2)z|=1<<i;
          if(parity(ell&z))return false;
        }
        start=end+1;
      }
    return true;
  });
}
const keys=S.flatMap(s=>S.filter(t=>pair(s,t)).map(t=>(s<<8)|t));
const adj=new Map(keys.map(k=>[k,S.filter(u=>pair(k&255,u)&&
               triple(k>>8,k&255,u)).map(u=>((k&255)<<8)|u)]));
let active=keys, stages=[keys.length];
while(true){
  const universe=new Set(active);
  const incoming=new Set(active.flatMap(k=>adj.get(k)).filter(k=>universe.has(k)));
  const keep=active.filter(k=>incoming.has(k)&&adj.get(k).some(j=>universe.has(j)));
  if(keep.length===active.length)break;
  stages.push(keep.length);active=keep;
}
const arcs=[...adj.values()].reduce((s,x)=>s+x.length,0);
if(S.length!==45||arcs!==64||String(stages)!=="309,14,5,3,1"||
   String(active)!=="0")throw Error("Rule 30 universal-bank certificate");
```
