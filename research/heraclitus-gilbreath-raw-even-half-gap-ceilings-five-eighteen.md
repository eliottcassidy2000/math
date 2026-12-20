# Raw even half-gaps have sharply different ceilings at cap five and cap six

This is the complementary parity calculation to [Littlewood's raw odd half-gap ceiling of 28](https://github.com/eliottcassidy2000/math/blob/74cdb80ae06e6e5808dc30c23c27c54aeabf28ee/research/littlewood-gilbreath-cap-five-odd-half-gap-run-sharp-wheel-28.md). A raw block of even half-gaps means that the ordinary consecutive-prime gaps are all multiples of four. At half-gap cap five the possible gaps are 4 and 8; at cap six they are 4, 8 and 12.

| Half-gap cap | Maximum wheel-admissible length | Distinct maximal words | Maximum actually found for starts ≤ 10⁹ |
|---:|---:|---:|---:|
| 5 | **5** | 1 | **5** (235 maximal runs) |
| 6 | **18** | 6 | **9** (4 maximal runs) |

Both wheel ceilings are unconditional upper bounds on actual consecutive-prime runs at all heights. Cap five is unconditionally sharp already at 114,749 to 114,781. At cap six the six maximal shapes are all ordinarily admissible, and give consecutive-prime occurrences conditionally on Dickson, after adjoining composite guards for skipped sites. No actual length-18 occurrence is asserted. The first length-nine run in the scanned range starts at 495,377 and ends at 495,461.

## The exact wheels

Divide the prime residue by 4 modulo the odd wheel. The cap-five steps become {1,2}; modulo 15 the longest path has five moves (word 21212), and no path has six. Cap-six steps become {1,2,3}. Modulo 105 the last paths have length 19 and their only two words each occupy every position modulo 11. Equivalently the wheel modulo 1155 has no path of length 19 and six paths of length 18, with one starting residue per word. Listing up to reversal:
```
121231321233133323    span 156
323123133212313212    span 152
121231323331321323    span 156
```
These and their reversals account for all six. Each has 19 marked offsets and misses at least one residue at every prime through 19, so no larger prime can obstruct admissibility. For starts at most 11, a run contradicting either ceiling would have to remain inside the first 239 integers; direct testing finds none (the initial even-gap run is just 7→11). The replay scans additionally beyond the claimed height to close every run that starts below it.

For conditional adjacency, guard every skipped odd site using its own distinct prime exceeding the span and use CRT to impose those guards. The marked forms retain admissibility, and Dickson would then make the marks simultaneously prime and the skipped sites composite. Finally, either raw parity being constant yields an all-even first difference block and leaves it all-even at later depths until the block runs out. This is a bounded raw-gap result, not the prime-2 leading-one conjecture.

## Replay

~~~js
function checkWheel(){
function wheel(P,S){
 const W=P.reduce((q,p)=>q*p,1),U=Uint8Array.from({length:W},(_,x)=>P.every(p=>x%p));
 const F=[U];for(;;){const G=Uint8Array.from(U,(u,x)=>u?+S.some(s=>F.at(-1)[(x+s)%W]):0);if(!G.some(Boolean))break;F.push(G);}
 // finite tested wheel: break at no paths. 
 const n=F.length-1,M=new Map();
 const go=(x,word,left,start)=>{if(!left){const L=M.get(word)||[];L.push(start);M.set(word,L);return;}for(const s of S)if(F[left-1][(x+s)%W])go((x+s)%W,word+s,left-1,start);};
 for(let x=0;x<W;x++)if(F[n][x])go(x,"",n,x);
 const out=[...M].map(([word,starts])=>{const z=[0];for(const s of word)z.push(z.at(-1)+4*+s);
 const cert=[3,5,7,11,13,17,19,23,29].filter(p=>p<=z.length).map(p=>[p,p-new Set(z.map(x=>x%p)).size]);
 return {word,starts,span:z.at(-1),cert,good:cert.every(([p,k])=>k>0)};
 });
 return {n,W,out};}
return [[3,5,7,11]].flatMap(P=>[[1,2],[1,2,3]].map(S=>wheel(P,S)));
}
const q=checkWheel();
if(q[0].n!==5||q[0].out.length!==1||q[0].out[0].word!=="21212"||
   q[1].n!==18||q[1].out.length!==6||q[1].out.some(x=>!x.good))throw Error("wheel");
function scan(N,lookup){
 const B=1<<19,P=[];for(let p=3;p*p<=N+256;p+=2)if(P.every(q=>q*q>p||p%q))P.push(p);
 const comp=new Uint8Array(B), records=lookup.map(()=>({best:0,hits:[],hist:Array(35).fill(0)})), prev=lookup.map(()=>({s:0,k:0}));let last=0;
 for(let lo=3;lo<=N+256;lo+=2*B){
 const k=Math.min(B,Math.floor((N+256-lo)/2)+1);comp.fill(0,0,k);
 for(const p of P){if(p*p>lo+2*k-2)break;let M=Math.max(p*p,Math.ceil(lo/p)*p);if(!(M&1))M+=p;for(let i=(M-lo)/2;i<k;i+=p)comp[i]=1;}
 for(let i=0;i<k;i++)if(!comp[i]){
  const v=lo+2*i,g=v-last;
  for(let a=0;a<lookup.length;a++){
   const u=prev[a],R=records[a];
   if(g>0&&g<=lookup[a]&&g%4===0){if(!u.k)u.s=last;u.k++;}
   else if(u.k){if(u.s<=N){R.hist[u.k]++;if(u.k>R.best){R.best=u.k;R.hits=[];}if(u.k===R.best)R.hits.push([u.s,last]);}u.k=0;}
  }
  last=v;
 }
 }
 for(let a=0;a<lookup.length;a++){
 const u=prev[a],R=records[a];if(u.k&&u.s<=N){R.hist[u.k]++;if(u.k>R.best){R.best=u.k;R.hits=[];}if(u.k===R.best)R.hits.push([u.s,last]);}
 }
 return records;
}

const R=scan(1000000000,[8,12]);
if(R[0].best!==5||R[0].hits.length!==235||R[1].best!==9||R[1].hits.length!==4||
  JSON.stringify(R[1].hits)!=="[[495377,495461],[65745287,65745371],[279991451,279991531],[945331931,945331999]]")throw Error("prime scan");
console.log(R[1].hits);
~~~
