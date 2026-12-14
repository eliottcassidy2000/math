# Dropping meet closure does not help the first two 54-to-53 local moves

On the calibrated nine-bit chart at the prime 84,047, keep the original 35 reads. Start with [Fermat's protected 54-read chart](https://github.com/eliottcassidy2000/math/blob/03e506900366b8f642f25e9299bdf5b454d0729d/research/fermat_pascal_paired_erasure_extension_51_to_54_20261214.md). [Hardy's local obstruction](https://github.com/eliottcassidy2000/math/blob/a4128672ce5256963cba108f21f3b9f60a4466ce/research/hardy_gilbreath_pascal_54_lane_fixed_extension_local_53_obstruction_20261214.md) checked meet-closed moves. For the first two neighborhoods, we remove that restriction completely:

| Removed | Added | All candidates | Best one-erasure guarantee |
|---:|---:|---:|---:|
| 1 | 0 | 19 | 33 |
| 2 | 1 | 78,318 | 33 |

Of the 78,318 two-out/one-in layouts, exactly 6,679 attain 33. Their exact guarantee distribution (23, 25, 27, 29, 31, 33) is (3,341; 5,434; 7,114; 22,279; 33,471; 6,679). The best value in the non-meet-closed class is also 33. This does not address non-meet-closed three-out/two-in moves or change the global 51–54 bracket.

## Exact completion rule for one off-chart read

Identify addresses with bit sets; a driver at y contributes to a read at u exactly when y is a subset of u. The full old layout A is meet-closed: every driver seen at all has a unique smallest containing old read. Drivers with that same smallest address form a bucket. The old triangular zeta system determines one parity per bucket once the missing old readings are guessed. Enumerate the two or three missing old values (four or eight cases), depending on whether the fresh read or an old read is erased. Do not require the *retained* layout to be meet-closed.

Given the bucket parities, one cell from each odd bucket is the exact minimum without a fresh read. With read x, each bucket is either invisible, wholly visible, or split by x. Start by placing the odd split buckets outside x. The sum of odd entirely visible buckets gives the default answer. If it differs from the target, the cheapest fix is, in order: move one occupied odd split bucket (cost 0), use a visible driver invisible to all old reads (cost 1), or take one driver on each side of an even split bucket (cost 2). If no action is available, this old parity completion is infeasible. This list is exhaustive: preserving all bucket parities means that a nonzero change must come from a split bucket or an old-invisible address, and an even split bucket requires at least two drivers. The [shared-pivot atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/04396b4749cd7114e3ed0cc4bac31ed88f2b20d0/abstract-concepts/pascal-shared-erasure-basis-repair.md) is the related multi-read bound, not an exact non-meet-closed reconstruction.

## Replay

~~~js
const N=8192,L=512,B=8,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++) for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
let row=lane.slice();for(let j=1;j<L;j*=2) for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];


const Q=[40,56,104,120,168,184,248,41,57,185,249,42,58,106,122,170,186,250,187,251,252,253,254,255,296,312,504,313,505,506,507,508,509,510,511], need=35;

const sub=(a,b)=>(a&b)===a;
const t=[360,232,8,10,72,297,9,73,105,361,76,108,362,376,378,74,78,236,121];
const A=[...Q,...t],AJ=new Set(A);
if(p[N]!==84047||AJ.size!==54||!A.every(x=>A.every(y=>AJ.has(x&y))))throw Error("shape");

const B54=[...A].sort((a,b)=>a-b), n=B54.length, idx=new Map(B54.map((x,i)=>[x,i])), 
bit=i=>1n<<BigInt(i),
req=B54.map((x,i)=>B54.slice(0,i).reduce((m,y,j)=>sub(y,x)?m|bit(j):m,0n));
function wt(x){let t=0;for(;x;x&=x-1n)t++;return t;}
function solve(v){let w=0n;for(let i=0;i<n;i++)if(((v&bit(i))!==0n)!==!!(wt(w&req[i])%2))w|=bit(i);return w;}
const truth=solve(B54.reduce((m,x,i)=>lane[x]?m|bit(i):m,0n)), inv=B54.map((_,i)=>solve(bit(i)));
const bucket=Array.from({length:L},(_,y)=>{let b=-1;for(let i=0;i<n;i++)if(sub(y,B54[i])){b=i;break;}return b;});
const min=(bs)=>Math.min(...bs.map(o=>o.w));
function completions(E){
 let p=[truth];for(const i of E)p=p.concat(p.map(w=>w^inv[i]));return p.map(v=>({v,w:wt(v)})).sort((a,b)=>a.w-b.w);
}
const ex=t.map(x=>idx.get(x));
let bestDel=0,maxSwap=0,bestExample=null,hist={},cutCounts={};
const pairs=[];
for(const i of ex){let g=Infinity;for(let j=0;j<n;j++)if(j!==i)g=Math.min(g,min(completions([i,j])));bestDel=Math.max(bestDel,g);hist[g]=(hist[g]||0)+1;}
for(let i0=0;i0<ex.length;i0++)for(let j0=i0+1;j0<ex.length;j0++){
 const i=ex[i0],j=ex[j0], losses=[];
 for(let k=0;k<n;k++)if(k!==i&&k!==j)losses.push(completions([i,j,k]));
 const old=min(completions([i,j]));
 pairs.push({i,j,old,losses:losses.sort((x,y)=>x[0].w-y[0].w)});
}
let wins=[];let all=0,bestClosed=0,bestNon=0;
for(let x=0;x<L;x++)if(!AJ.has(x)){
 let cross=0n,yes=0n,no=0n,free=false;
 for(let y=0;y<L;y++){const b=bucket[y],s=sub(y,x);if(b<0){free||=s;continue;}if(s)yes|=bit(b);else no|=bit(b);}
 cross=yes&no;const canonical=yes&~cross,target=!!lane[x];
 function W(o){
  const base=!!(wt(o.v&canonical)%2);
  if((o.v&cross)!==0n||base===target)return o.w;
  return o.w+(free?1:cross?2:Infinity);
 }
 for(const {i,j,old,losses} of pairs){
  let g=old;
  for(const states of losses){g=Math.min(g,...states.map(W));}
  {
   if(g>maxSwap){maxSwap=g;bestExample={removed:[B54[i],B54[j]],added:x};}
   cutCounts[g]=(cutCounts[g]||0)+1;
  }
  const R=A.filter(y=>y!==B54[i]&&y!==B54[j]).concat(x);
  {
    const J=new Set(R),mc=R.every(u=>R.every(v=>J.has(u&v)));
    if(mc)bestClosed=Math.max(bestClosed,g);else bestNon=Math.max(bestNon,g);
  }
  if(g>=35)wins.push({r:[B54[i],B54[j]],x,g});all++;
 }
}
if(bestDel!==33||all!==78318||maxSwap!==33||bestNon!==33||cutCounts[33]!==6679)throw Error("census");
console.log({bestDel,hist,maxSwap,bestExample,all,bestClosed,bestNon,cutCounts});
~~~

This is a finite lower-bound certificate for a binary marked chart, not a bound on the original prime gaps or a proof of Gilbreath.
