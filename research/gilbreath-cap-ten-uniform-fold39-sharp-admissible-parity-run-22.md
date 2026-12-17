# Uniform cap-ten fold-39 parity run bound: 22

For any block of actual consecutive primes with all supporting full gaps at most 10, a constant-parity run at fold 39 of the half-gaps has length **at most 22**. The bound holds uniformly over the length of the supporting block. It is sharp for admissible patterns: at support length 62 primes (61 half-gaps), exactly **42** admissible normalized words attain length 22, including 40 zero rows and two one rows after the actual absolute-difference folds. No prime occurrence of these words is asserted.

The [72–75-site extremal census](https://github.com/eliottcassidy2000/math/blob/c09869bebe6b1d12691818ffcdb12d3db5187125/research/littlewood-gilbreath-cap-ten-extremal-fold39-run-census.md) gives stronger bounds for those longer hosting blocks, but did not cover shorter isolated supports. This proof only needs the shortest core supporting a forbidden run. It uses the [wheel-barrier cut](https://github.com/eliottcassidy2000/math/blob/64cbca4cfd0dc5eec25b86cc91456751bd9221b0/research/gilbreath-fold39-cap6-vacuous-cap8-at-most-one.md) and a two-track Pascal test instead of enumerating all cap-five half-gap words.

## Why two synchronized paths suffice

A folded parity at depth 39 is the XOR of the eight input parities at offsets 0–7 and the eight at 32–39. Write b_i for the input gap parity and put d_i=b_i XOR b_(i+32). A run of L constant outputs is equivalent to all L overlapping eight-bit windows of d having the same XOR, or exactly d_(i+8)=d_i wherever both sides occur. There are L+7 paired positions.

For L≤25 the two tracks use disjoint input steps: one starts at the first position and the other starts at the position reached after exactly 32 steps. The first track has L+7 tested steps, then an untested bridge of 25−L steps to that named seam. The second has L+7 steps, so the whole support needs L+39 gaps. Fix a seam in the allowed-site graph. A state keeps one current site on each track and the first eight paired XOR bits. At every move each track takes an allowed half-gap of size 1–5. After the first eight moves, mandate the paired XOR from the stored eight-bit word. At every stage keep the left endpoint only if it can still reach the seam in exactly the remaining number of steps (including the bridge), and prune right endpoints with too few remaining steps. These two checks are ordinary backward path counts for existence. This procedure is exact on a fixed component: a passing path reconstructs the full word with an actual bridge, and every legal word traces a passing path. There is no need to assume parity determines unsigned heights.

## Wheel completeness and actual primes

Use half-coordinate sites coprime to the odd wheel through 19, cutting at successive survivor gaps >5. The integer cut at 12 is inside the wheel gap 8→16; take exactly one period. Keep components at least as large as the required support, normalize by translation, and deduplicate. For each added prime 23,29,31 delete in turn each possible forbidden residue and re-cut. Normalizing just permutes the next possible hole labels. If a set is prime-admissible, every selected interval with step cap 5 remains within one component through this process; deletion never reconnects a barrier. Here are exact results; state totals count merged reachable states per step and seam.

| L tested | Points needed | last wheel prime | normalized components | states visited | accepted |
|---:|---:|---:|---:|---:|:---|
| 25 | 65 | 19 | 40 | 317869 | yes |
| 25 | 65 | 31 | 550 | 171886 | no |
| 24 | 64 | 31 | 710 | 282497 | no |
| 23 | 63 | 31 | 956 | 453943 | no |
| 22 | 62 | 31 | 1392 | 714144 | yes |

For actual primes greater than 31 this excludes L=23 directly and hence every longer run by restriction to a subwindow. If the supporting block starts at any prime at most 31 it cannot cross 113→127 under cap 10, and there are only 30 primes through 113. It cannot contain the 63 points at issue. This supplies the same upper bound for actual primes without a starting-prime proviso.

For L=22 backtrack the final paired states and enumerate the short bridges, then deduplicate full words. All 42 resulting normalized words pass the remaining prime tests at 37,41,43,47,53,59,61; primes >62 cannot be covered by their 62 points. Ordinary integer folding produces the exact rows reported above. Thus both parity choices attain the ceiling in the admissible model. Example half-gap tapes for zero and one, respectively:

    3432333433234213515135153334335432345334332124351515315151543
    3343533433234515151351323334335435453124332343231515312451543

A normalized parity run bound transfers to an exact zero run without needing binary cooling (zero always has even parity); no conclusion for arbitrary unsigned divisibility follows from parity alone.

## Replay

```js
function wheelComponents(ps,G,min,visit){
const W=ps.reduce((x,y)=>x*y,1), mark=new Uint8Array(W);
for(const p of ps)for(let x=0;x<W;x+=p)mark[x]=1;
let v=[]; for(let i=12;i<W+12;i++)if(!mark[i%W]){
if(v.length&&i-v.at(-1)>G){if(v.length>=min)visit(v);v=[]}v.push(i);
}if(v.length>=min)visit(v);
}
function shapes(min, maxPrime){
 const f=wheelComponents;
 let A=new Map(),add=(B,a)=>{if(a.length<min)return;let z=a.map(x=>x-a[0]);B.set(z.join(),z);};
 f([3,5,7,11,13,17,19],5,min,a=>add(A,a));
 let cnt=[[19,A.size]];
 for(const p of [23,29,31,37,41,43,47,53,59,61,67,71,73]){
   if(p>maxPrime)break;
   const B=new Map();for(const a of A.values())for(let r=0;r<p;r++){
     let z=[];for(const x of a)if(x%p!==r){if(z.length&&x-z.at(-1)>5){add(B,z);z=[]}z.push(x)}add(B,z);
   }A=B;cnt.push([p,A.size]);
 }
 return {A,cnt};
}
function maxFoldConstant(minL,maxPrime){
 const k=minL+7,need=minL+40,{A,cnt}=shapes(need,maxPrime);let visited=0, words=new Set();
 for(const a of A.values()){
  const n=a.length, edges=a.map((x,i)=>{let e=[];for(let j=i+1;j<n&&a[j]-x<=5;j++)e.push(j);return e});
  const back=a.map(()=>[]);for(let i=0;i<n;i++)for(let j of edges[i])back[j].push(i);const lg=new Uint8Array(n);for(let i=n;i--;)for(const j of edges[i])lg[i]=Math.max(lg[i],1+lg[j]);
  const stamp=new Uint32Array(n*n*256);let cnt=0;
  for(let seam=1;seam<n;seam++)if(lg[seam]>=k){
   const lp=[new Uint8Array(n)];lp[0][seam]=1;
   for(let z=1;z<=32;z++){
     let l=new Uint8Array(n);for(let i=0;i<seam;i++)if(edges[i].some(j=>lp[z-1][j]))l[i]=1;lp.push(l);
   }
   let here=[];for(let i=0;i<seam;i++)if(lp[32][i])here.push((i*n+seam)*256);
   let layers=[new Set(here)];for(let t=0;t<k&&here.length;t++){
     let there=[];cnt++;
     for(const u of here){
       const z=u>>>8,i=Math.floor(z/n),j=z%n,m=u&255;
       for(const ii of edges[i])if(lp[31-t][ii])for(const jj of edges[j])if(lg[jj]>=k-1-t){
         const b=(a[ii]-a[i]+a[jj]-a[j])&1;
         if(t>=8&&b!==((m>>(t&7))&1))continue;
         const v=(ii*n+jj)*256+(t<8?m+(b<<t):m);
         if(stamp[v]!==cnt){stamp[v]=cnt;there.push(v);}
       }
     }
     visited+=there.length;here=there;layers.push(new Set(here));
   }
   if(here.length){
 function add(left,right,tape,z){
  if(z===seam){let s0=left[0],w=[...left,...tape,...right.slice(1)].map(i=>a[i]-a[s0]);words.add(w.join(","));return;}
  for(let i of edges[z])if(lp[31-k-tape.length][i])add(left,right,[...tape,i],i);
 }
 function rec(t,i,j,m,left,right){
  if(t===0){add(left,right,[],left.at(-1));return;}
  const b=(m>>((t-1)&7))&1, mm=t<=8?(m&~(1<<(t-1))):m;
  for(let ii of back[i])for(let jj of back[j])if(((a[i]-a[ii]+a[j]-a[jj])&1)===b&&layers[t-1].has((ii*n+jj)*256+mm))rec(t-1,ii,jj,mm,[ii,...left],[jj,...right]);
 }
 for(let u of here){const z=u>>>8,i=Math.floor(z/n),j=z%n;rec(k,i,j,u&255,[i],[j]);}
}
  }
 }
 let tally={},yes=[];for(const s of words){const a=s.split(",").map(Number),p=[37,41,43,47,53,59,61].find(p=>new Set(a.map(x=>x%p)).size===p);tally[p]=(tally[p]??0)+1;if(!p){let w=a.slice(1).map((x,i)=>x-a[i]); for(let j=0;j<39;j++)w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));yes.push({word:a.slice(1).map((x,i)=>x-a[i]).join(""),w:w.join("")});}}return {visited,cnt:A.size,total:words.size,tally,yes};
}
const bad=maxFoldConstant(23,31), good=maxFoldConstant(22,31);
if(bad.total!==0||good.total!==42||good.yes.length!==42||
   good.yes.filter(x=>x.w==="0".repeat(22)).length!==40||
   good.yes.filter(x=>x.w==="1".repeat(22)).length!==2)throw Error("census");
```

Only the local full-gap cap of ten is used. The unrestricted leading-one wall remains open.
