# Three extra named reads repair one wrong cap-ten frontier report

This sharpens [Weil's erasure census](https://github.com/eliottcassidy2000/math/blob/20fb42015055a5a27c7997fc381d585fb213eea5/research/weil-gilbreath-cap-ten-frontier-one-two-erasure-census.md) and [Littlewood's full inverse fiber](https://github.com/eliottcassidy2000/math/blob/d544edc6d4e70baf7eaf049e96fd24b5d71ae49d/research/littlewood-gilbreath-row-three-inverse-wheel-seven.md). Assume the 46 gaps are in {2,4,6,8,10}, the occupied sites pass the entire prime wheel, and the span 292 is trusted. We treat the two known tapes with the reference third difference row as *one class*. We do not ask to distinguish the two tapes.

**Sharp repair result.** Read all 43 third-row entries and add named reports taken from the original gap row, first or second difference row, or the prefix positions relative to the first site. Exactly **three** additional reports are necessary and sufficient to recognize the target class even when one entry of the combined report can be wrong. If only prefix positions are used, read the three sites at reference offsets 60, 282, and any one of 88, 96, 100. These are the zero-based positions 11,44 and one of 15,16,17 when the anchored starting site is omitted. There are exactly three such prefix-position banks; there are 16 optimal gap-only banks, 528 using any cells in rows 0–2, and 882 mixing those with prefix positions (treating different physical report addresses as distinct).

**Why one wrong report reduces to the double-erasure census.** Two different exact reports can be made equal by at most one corruption in each iff their Hamming distance is at most two. The distance between the target row and a rival is therefore already sufficient unless it is exactly two (there is no distance-one rival by the prior one-erasure result). Every distance-two rival must occur in one of the three reopened erased pairs, which yield five rivals in total. Comparing each rival to each target tape gives ten obligations; an added read discharges a pair precisely when their physical values differ there. The three prescribed position reads hit all ten. For the lower bound, take the original reference tape and one rival from each erasure pair, specifically the lone shift 60→58, the three-position move, and the lone shift 282→288. The three sets of allowable added addresses distinguishing these pairs are disjoint, so two reports cannot suffice even in the mixed bank. The exact counts below are a hitting-set enumeration on these ten obligations, not a probabilistic model.

This converts an erasure failure into a physical check, as in a named tournament comparison bank. It does not recover prime adjacency: all candidates are congruence-admissible tapes, not established consecutive-prime windows.

```js
const pos=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292];
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i])), A0=D(pos).map(x=>x/2), W=D(D(D(A0))), P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47], F=P.map(p=>(1n<<BigInt(p))-1n);
const L=new Map;
for(const H of [[8,12],[12,16],[41,42]]){
function dfs(g,s,m){
 if(g.length===46){if(s===292)L.set(g.join(),[...g]);return;}
 for(let a=1;a<=5;a++){
  if(s+2*a+2*(45-g.length)>292||s+2*a+10*(45-g.length)<292)continue;
  if(g.length>=3&&!H.includes(g.length-3)&&D(D(D([...g.slice(-3),a])))[0]!==W[g.length-3])continue;
  const z=s+2*a,n=m.map((x,i)=>x|(1n<<BigInt(z%P[i])));
  if(n.some((x,i)=>x===F[i]))continue;
  g.push(a);dfs(g,z,n);g.pop();
 }
}
dfs([],0,P.map(()=>1n));
}
const arr=[...L.values()], dif=(a,b)=>a.flatMap((v,i)=>v===b[i]?[]:[i]);
const inside=a=>dif(D(D(D(a))),W).length===0;
const core=arr.filter(inside), rivals=arr.filter(a=>!inside(a)), pair=core.flatMap(a=>rivals.map(b=>[a,b]));
function Posi(a){let x=0;return a.map(y=>x+=2*y);}
const banks={gap:[a=>a],lower:[a=>a,D,a=>D(D(a))],sites:[Posi],all:[a=>a,D,a=>D(D(a)),Posi]};
const results={};
for(const [type,fs] of Object.entries(banks)){
const seen=[];
for(let d=0;d<fs.length;d++)for(let j=0;j<fs[d](A0).length;j++){
 let h=0;for(let a=0;a<pair.length;a++)if(fs[d](pair[a][0])[j]!==fs[d](pair[a][1])[j])h|=1<<a;
 if(h)seen.push([d,j,h]);
}
const full=(1<<pair.length)-1,count=[],witness=[];let b=0;
function find(start,used,v){
 if(v.length===b){if(used===full){count[b]++;if(witness.length<8)witness.push(v);}return;}
 for(let j=start;j<seen.length;j++)if((used|seen[j][2])!==used)find(j+1,used|seen[j][2],[...v,seen[j]]);
}
for(b=1;b<=5;b++){count[b]=0;find(0,0,[]);if(count[b])break;}
results[type]={b,count,witness,seen};
}

if(core.length!==2||rivals.length!==5)throw Error("frontier");
for(const [k,w] of Object.entries({gap:16,lower:528,sites:3,all:882}))
if(results[k].b!==3||results[k].count[3]!==w)throw Error(k);
```


## Feedback reduces the worst-case repair from three to two

Read the entire third row first. If it agrees exactly with the reference, the true tape is in the class; if it differs at two or more addresses, it is not. For a single discrepant address, an outside tape could create that transcript only by differing at exactly two addresses, with its value at the reported discrepancy agreeing with the reported value. Both hypotheses have already spent their one error; the subsequent reports are therefore correct for either hypothesis.

The only ambiguous transcripts have a 1 at the following single discrepancy (zero-based):
- 8: inspect the site with reference offset 60;
- 12: inspect the two sites with reference offsets 60 and 88;
- 16: inspect the site with reference offset 88;
- 41 or 42: inspect the site with reference offset 282.

In other single-discrepancy cases the target class is forced. The checks follow directly from the five rivals. At 12, the lone 60→58 rival and the three-position rival *have the same third-row transcript* after a single error on either. Relative to the reference tape their permissible distinguishing addresses are disjoint, as in the fixed-bank proof. Hence no choice of a single added lower-row or prefix-position read can settle that transcript. Two adaptive extras are sharp under the same report rules, and most ambiguous transcripts need only one.
