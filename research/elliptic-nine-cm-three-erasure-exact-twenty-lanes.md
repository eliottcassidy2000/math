# Exactly twenty lanes survive three whole-lane erasures in the nine-CM wheel

The unrestricted sharp answer is **20**, density **20/512=5/128**, for the multiquadratic wheel of the nine rational CM fields. This concerns determination of Q-isogeny classes from cofinite exact Frobenius trace streams, not computing rank from finitely many primes or proving BSD.

The [20-lane Golay witness and the 18-lane exclusion](https://github.com/eliottcassidy2000/math/blob/adfaa5d154f22dae15eb0b473c51a7ea89b78356/research/elliptic-nine-cm-three-erasure-golay-19-20.md) were already established independently by [Gauss](https://github.com/eliottcassidy2000/math/blob/08466a9782c504cd090484ca8f5175e06179e9f0/research/gauss-elliptic-three-erasures-nineteen-twenty-bracket.md), and [Hadamard gave a second 20-lane construction](https://github.com/eliottcassidy2000/math/blob/19b44021b1780ca4ca1c89ab313b055ecf70694f/research/hadamard-elliptic-three-erasure-twenty-affine-direction-lanes.md). At 19, support weights must be five or six. The earlier work excludes both uniform types ([all-five](https://github.com/eliottcassidy2000/math/blob/44cc512357cd30131a6137ab43d0a8267ed24903/research/elliptic-nineteen-lane-all-five-exhausted.md), [all-six](https://github.com/eliottcassidy2000/math/blob/adfaa5d154f22dae15eb0b473c51a7ea89b78356/research/elliptic-nine-cm-three-erasure-golay-19-20.md)), and the [outside projection join](https://github.com/eliottcassidy2000/math/blob/d3ae3b0ca082559ecc4a7e71c38cd7d520229773/research/elliptic-nineteen-lane-mixed-weight-five-cap.md) excludes mixed banks with five through eight weight-five rows. This note exhausts all four remaining mixed profiles.

## Exact residual search

Pin a weight-six row R. By the [canonical residual theorem](https://github.com/eliottcassidy2000/math/blob/aac8360a36f047a2c9ec2b39ae6d79800b183c9e/research/hadamard-elliptic-nineteen-lane-weight-six-canonical-residual.md), the outside projection is the eight-dimensional check kernel on the thirteen affine points labeled 3,…,15; the check is even size and XOR-zero of their labels. Code masks use the low thirteen bits for those points and the high six for the inside coordinates of R. The eight other named rows must give an independent outside basis. The possible outside/inside weights are (4,1) for a five-row and (4,2) or (6,0) for a six-row. Distinct five-rows meet in at most one lane, a five- and a six-row meet in exactly one, and two six-rows meet in zero or two.

Search the k weight-five rows first, in increasing order of their outside mask. The group of affine maps preserving the deleted triple has exactly three orbits on the 55 planes; the code computes their minimal representatives (30,102,561 in this mask convention). It suffices to start at one of these: among the outside masks of the five-rows in a valid bank, choose a mask whose orbit has the least minimum, and transport it to that minimum. All the other five-rows then sort after it. The inside coordinates are freely permutable at this point. At each depth, only permute inside coordinates with identical membership patterns in the previously chosen rows, and try one inside mask for each sorted list of selected membership patterns. These permutations fix the whole prefix, so choosing the representative cannot lose any extension.

Once the five-rows are fixed, sort the six-rows by putting their outside weight-four group first and then their outside weight-six group, in increasing numeric order within each. The outside candidate filters use only necessary intersection conditions. For every weight-six candidate with an empty inside part, its intersection with any other six-row is already determined outside and must be even.

For a prefix keep all subset XORs W of its nonpinned rows. A fresh row c must have outside mask not in the current span. Its new coset of words is W+c, plus the lifts obtained by toggling R. Test the words of W, with either lift, against the new support c, and test W+c, also with either lift, against every old named support. In each test demand at least four outside bits. In the W test skip the zero representative: its only nonzero lift R has at least four outside bits relative to c by the pairwise checks. The untested comparison of W+c against c is identical outside c to the W test, and comparisons against R hold by the residual code. Independence rules out a fresh coset word being an earlier named row, so none of these tests accidentally rejects a permissible exception. A prefix failure cannot be repaired by adding rows.

The replay reaches the following numbers of prefixes (depth counts nonpinned named rows). No profile reaches depth seven, let alone the required eight:

    k  depth 4  depth 5  depth 6  depth 7
    1    15584    23872     4592        0
    2    16829    24990     6388        0
    3    11608    21568     6028        0
    4     4740    13106     3316        0

In particular no gluing of the six inside positions survives, even if a proposed address reuse or a zero lane were permitted in the search. The rank and named off-support tests come from [Riemann's trace-bank criterion](https://github.com/eliottcassidy2000/math/blob/38b0e6fb901e812284cfa5e653cffbfa32451989/research/riemann-elliptic-multiquadratic-lanes-and-unique-mod24-triple.md). Combined with the explicit upper bank, this settles the finite optimization for three erased lanes.

```js

const kpc=new Uint8Array(1<<19);for(let i=1;i<kpc.length;i++)kpc[i]=1+kpc[i&(i-1)];
const R=63<<13,M=8191,O4=[],O6=[];
for(let x=0;x<=M;x++){let p=kpc[x];if(p!==4&&p!==6)continue;let c=0;for(let i=0;i<13;i++)if(x>>i&1)c^=i+3;if(c===0)(p===4?O4:O6).push(x);}
const perms=[];
function lin(V){if(V.length===16){for(let t=0;t<3;t++)if([0,1,2].every(j=>(V[j]^t)<3))perms.push(V.slice(3).map(x=>(x^t)-3));return}for(let b=1;b<16;b++)if(!V.includes(b))lin([...V,...V.map(x=>x^b)]);}
lin([0]);const first=O4.filter(x=>!perms.some(P=>{let y=0;for(let j=0;j<13;j++)if(x>>j&1)y|=1<<P[j];return y<x;}));
function run(k){
let stats=Array.from({length:9},()=>[0,0]),ans,has=new Uint8Array(8192);has[0]=1;
function go(rows,W,Q4,Q6){
 if(ans)return;
 const d=rows.length;stats[d][0]++;
 if(d===8){ans=[R,...rows];return;}
 const f=d<k;
 let signatures=Array.from({length:6},(_,j)=>rows.reduce((s,c,i)=>s+(((c>>(13+j))&1)<<i),0));
 const masks=[[],[],[]],keys=[new Set(),new Set(),new Set()];
 for(let y=0;y<64;y++){let n=kpc[y];if(n>2)continue;let key=signatures.filter((_,j)=>y>>j&1).sort((x,y)=>x-y).join(",");if(!keys[n].has(key)){keys[n].add(key);masks[n].push(y<<13);}}
 function add(t,ii,i,arr4,arr6){
  if(has[t])return;
  for(let inb of masks[ii]){
   let c=t|inb,good=true;
   for(let j=0;j<d;j++){let inter=kpc[c&rows[j]];
    if(d<k?inter>1:j<k?inter!==1:inter!==0&&inter!==2){good=false;break;}}
   if(!good)continue;stats[d][1]++;
   let B=[];
   for(let w of W){
    if(w&&Math.min(kpc[w&~c],kpc[(w^R)&~c])<4){good=false;break;}
    let v=w^c;
    for(let u of rows)if(Math.min(kpc[v&~u],kpc[(v^R)&~u])<4){good=false;break;}
    if(!good)break;B.push(v);
   }
   if(!good)continue;
   for(let v of B)has[v&M]=1;
   let new4=arr4.filter(x=>f?kpc[x&t]<=1:kpc[x&t]<=2&&(ii!==0||kpc[x&t]%2===0));
   let new6=arr6.filter(x=>f?kpc[x&t]===1:kpc[x&t]%2===0&&kpc[x&t]<=2);
   go([...rows,c],[...W,...B],new4,new6);
   for(let v of B)has[v&M]=0;
  }
 }
 if(f){
  const A=d?Q4.filter(x=>x>(rows.at(-1)&M)):first;for(let i=0;i<A.length;i++){let t=A[i];add(t,1,i,Q4,Q6);}
 }else{
  for(let i=0;i<Q4.length;i++)add(Q4[i],2,i,Q4.slice(i+1),Q6);
  for(let i=0;i<Q6.length;i++)add(Q6[i],0,i,[],Q6.slice(i+1));
 }
}
go([],[0],O4,O6);return {k,first,stats,ans}
}

const verdict=[1,2,3,4].map(run);
if(verdict.some(v=>v.ans||v.stats[7][0])) throw Error("A deeper mixed prefix survived");
console.log(verdict);
```

Archive transfers: [named no-reread Sudoku](https://github.com/eliottcassidy2000/math/blob/2fed35df560b77b572bc8b4c0a8b9b4f33392991/research/sudoku-full-stack-six-adaptive-no-rereads.md) separates physical coordinates from their choices; the [retimed Gilbreath handoff](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md) tracks a jointly feasible prefix, not just equal-sized endpoints; and the [Golay puncture hyperplane](https://github.com/eliottcassidy2000/math/blob/92ff8f3d24317d064f882498ebc0f50b7c9889c6/research/euler-elliptic-three-erasures-golay-puncture-hyperplane.md) shows why testing only deletions from the upper example could never establish the general lower bound.
