# The actual-prime 35-driver mask has Boolean optimum 47, outside every three-axis Young chart

**PROVED reduction; FINITE-EXACT optimization at prime 84,047.** [Fermat's natural 8×8×8 Young chart](https://github.com/eliottcassidy2000/math/blob/37c39ed11d2fda7e9ada9766f7c76971e91720d4/research/fermat_gilbreath_optimal_plane_partition_gap_mask_20261214.md) paid the required 35 late drivers with 52 cells, below the sphere (69) and spheroid (71). Keep only the intrinsic order of the Rule 90 Pascal matrix on the same 512 addresses: v precedes u when v is a bitwise submask of u. The exact optimum over **all** ideals of this Boolean poset is **47**. None of the **52** optimal masks is a coordinatewise Young ideal for any reordering of the nine bits into three three-bit axes, even if the place-value order inside each axis is arbitrary.

## What stays marked

The lane vector, actual consecutive primes, and late positional band are unchanged. The square Pascal matrix is Z[u,v]=1_(v subset u). For any submask ideal I, Z[I,outside I]=0 and Z[I,I] is unitriangular in numerical order. Thus the full chosen output vector has rank |I|, even after fixing arbitrary unselected lanes. Any unknown individual label in a selected lane can change the read, and the lane supports are disjoint. Since there are 16 raw prime labels per lane in this fixture, the optimal Boolean-ideal full read needs **752** raw bits in the free-input model, versus **832** for the original Young chart and **1104** for the spherical chart. Known marks or restricted true-prime input distributions can change that cost model. This is a structural place to separate named staircases from the binary square itself: reassigning the bit axes changes the allowed geometric masks, but not the matrix's submask relation. No new Gauss-circle estimate follows.

For the calibrated prefix the historical maximum is 72, the current left-wall value is 1, and the exact late suffix deficit is 2. The replay checks the entire late parity block against the actual absolute-difference edge and checks that deficit separately. The 35 selected paid cells contribute 70 to the earlier-driver certificate. The next true gap is 6. We do not infer the late-deficit gate from selected cells alone, assert a 72 cap at other primes, or prove the Gilbreath conjecture.

## Turn every unpaid ancestor into an explicit charge

Write a(u) in {0,1} for the known paid bit. For a paid address u, define Z(u) as the set of its *unpaid* submasks. For any set E of unpaid addresses, take every paid u with Z(u)⊆E. These eligible paid addresses are closed under passing to paid submasks. If at least q are eligible, the first q in increasing address order are still closed under paid submasks; adjoin their unpaid ancestors to get an ideal with exactly q paid and at most |E| unpaid. The converse follows because all unpaid ancestors of an ideal's paid addresses are already in that ideal. Thus the exact minimum is
```
q + min {|E| : at least q paid addresses u have Z(u) contained in E}.
```
This also handles a quota of *at least* q; paying extra cannot lower the optimum. It is an exact finite certificate method, not a general claimed polynomial-time algorithm.

To decide whether |E|≤b, hold a forced-unpaid set H, a forbidden set N, and a list of still-possible paid addresses. Delete any u with Z(u) hitting N, or with |Z(u)−H|>b−|H|. Neither test can turn back along a branch. If q addresses are already funded, stop; if fewer than q remain possible, reject. Otherwise split on an unpaid ancestor j still appearing among the unbought requirements. The YES branch adds all unpaid ancestors of j to H (one may assume E is an ideal in the induced unpaid subposet); the NO branch adds j to N. Branch order is irrelevant. Frequency is only a deterministic split heuristic. With b=11 the search exhausts 2,499 nodes with no witness. With b=12 one witness appears after 13 nodes. Thus 46 is impossible and 47 is attained.

## All equality cases and the three-axis obstruction

Run both branches even after one success. At the optimal budget, any funded terminal has exactly twelve charged ancestors; otherwise it would give the already excluded smaller solution. It cannot be extended by another unpaid address at that budget. The full replay visits 7,517 nodes and yields 24 distinct unpaid charge sets. Twenty-two fund precisely 35 addresses and two fund 36. Deleting maximal paid addresses until 35 remain yields exactly 52 distinct ideal masks. This deletion lists every possible 35-address paid subideal; any paid address outside a chosen subideal can be removed in some maximal-first order. Keeping all twelve charged addresses is valid, since they themselves form an ideal on the unpaid subposet and no strict subset can pay 35.

For a candidate ordered axis (a,b,c) whose bit weights are 1,2,4, fix all other bits. Each nonempty weight fiber must be an initial numeric segment of 0,…,7. Test the 9·8·7 candidate ordered triples independently. The mask can be a three-axis Young ideal exactly if three passing triples cover the nine bits disjointly: a coordinate downset is equivalent to the three kinds of fibers being initial segments. No optimal mask passes this exact cover. For the explicit 47-address witness below, the only legal triples are (0,1,8), (0,7,8), (1,7,8), (2,7,8); they share bit 8. Thus the strict separation is not an accident of the original axis order. The **exact best re-marked three-axis Young cost is 48**. The exclusion of all 47-cell cases gives the lower bound for arbitrary axis orderings. Among the 280 unordered partitions into internally increasing triples the exact search found an attaining chart: x=(0,4,5), y=(1,3,6), z=(2,7,8), each triple listed from least to most significant. Its nonempty z slices have row lengths (6,6,6,5,5), (2,2,2,2,1), (2,2,1), (2,2,1), (1), of sizes 28,9,5,5,1. The short replay below checks the attainment directly, so the 280-chart search is not required as a lower-bound premise.

## Replays

These two JavaScript blocks can be run separately. The first gives the explicit attaining witness and verifies the prime-prefix premises and the lower bound; the second repeats the input calculation and classifies all equality masks. Both use only integer arithmetic for the decision searches.

```js
const N=8192,L=512,B=8,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++) for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
let row=lane.slice();for(let j=1;j<L;j*=2) for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];
let D=[],last=p.slice(1,N+1).map((x,i)=>x-p[i]);
for(let t=0;last.length>1;t++){D.push(last.at(-1));const nxt=[];for(let j=0;j<last.length-1;j++)nxt.push(Math.abs(last[j+1]-last[j]));last=nxt;}D.push(last[0]);
for(let u=0;u<L;u++)if(row[u]!==((D[h*L+u-1]/2)&1))throw Error("not the actual folded block");
const G=Math.max(...p.slice(1,N+2).map((q,i)=>q-p[i]));



const need=35;
const bits=Array.from({length:512},(_,i)=>1n<<BigInt(i));
const count=x=>{let c=0;while(x){x&=x-1n;c++;}return c;};
const anc=bits.map((_,u)=>{let m=0n;for(let v=u;;v=(v-1)&u){if(!row[v])m|=bits[v];if(!v)break;}return m;});
const source=bits.map((_,u)=>u).filter(u=>row[u]);
function solve(limit){
 let nodes=0;
 function go(owned,denied,space){
  nodes++;
  const used=count(owned);if(used>limit)return null;
  const live=[],fund=[];
  for(const u of space){const a=anc[u];if(a&denied)continue;const rest=a&~owned;
   if(!rest)fund.push(u);else if(count(rest)<=limit-used)live.push([u,rest]);}
  if(fund.length>=need)return fund.sort((a,b)=>a-b).slice(0,need);
  if(fund.length+live.length<need)return null;
  const payments=fund.concat(live.map(([u])=>u)), freq=new Uint16Array(512);
  for(const [,a] of live)for(let m=a;m;m&=m-1n){
   const l=m&-m;
   // exact address of a one-hot bit
   const i=l.toString(2).length-1;freq[i]++;
  }
  let j=0;for(let i=1;i<512;i++)if(freq[i]>freq[j])j=i;
  const yes=go(owned|anc[j],denied,payments);
  return yes??go(owned,denied|bits[j],payments);
 }
 const witness=go(0n,0n,source);
 if(!witness)return {nodes};
 let zero=0n;for(const u of witness)zero|=anc[u];
 const selected=bits.flatMap((b,i)=>(b&zero)||witness.includes(i)?[i]:[]);
 for(const u of selected)for(let v=u;;v=(v-1)&u){if(!selected.includes(v))throw Error("closure");if(!v)break;}
 return {nodes,cost:selected.length,witness,selected};
}
let tail=0,deficit=-Infinity;
for(let i=D.length-2;i>=h*L-1;i--){deficit=Math.max(deficit,D[i]-tail);if(D[i]&2)tail+=2;}
const axes=[0,4,5,1,3,6,2,7,8], shape=[[6,6,6,5,5],[2,2,2,2,1],[2,2,1],[2,2,1],[1]];
let cells48=0,paid48=0;
for(let z=0;z<shape.length;z++)for(let y=0;y<shape[z].length;y++)for(let x=0;x<shape[z][y];x++){
 const u=x+8*y+64*z,a=axes.reduce((t,j,i)=>t+(((u>>i)&1)<<j),0);
 cells48++;paid48+=row[a];
}
if(cells48!==48||paid48!==35)throw Error("Young witness");
if(p[N]!==84047||p[N+1]-p[N]!==6||G!==72||deficit!==2||D.at(-1)!==1)throw Error("prime wall fixture");
for(let k=11;k<=12;k++){
 const o=solve(k);console.log({k,...o});if((k===11&&o.witness)||(k===12&&o.cost!==47))throw Error('wrong optimum');
}
```

```js
const N=8192,L=512,B=8,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++) for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
let row=lane.slice();for(let j=1;j<L;j*=2) for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];
let D=[],last=p.slice(1,N+1).map((x,i)=>x-p[i]);
for(let t=0;last.length>1;t++){D.push(last.at(-1));const nxt=[];for(let j=0;j<last.length-1;j++)nxt.push(Math.abs(last[j+1]-last[j]));last=nxt;}D.push(last[0]);
for(let u=0;u<L;u++)if(row[u]!==((D[h*L+u-1]/2)&1))throw Error("not the actual folded block");
const G=Math.max(...p.slice(1,N+2).map((q,i)=>q-p[i]));



const need=35;
const bits=Array.from({length:512},(_,i)=>1n<<BigInt(i));
const count=x=>{let c=0;while(x){x&=x-1n;c++;}return c;};
const anc=bits.map((_,u)=>{let m=0n;for(let v=u;;v=(v-1)&u){if(!row[v])m|=bits[v];if(!v)break;}return m;});
const source=bits.map((_,u)=>u).filter(u=>row[u]);

const good=new Map();let nodes=0;const limit=12;
function collect(owned,denied,space){
 nodes++;
 const c=count(owned);if(c>limit)return;
 const rem=limit-c,live=[],fund=[];
 for(const u of space){if(anc[u]&denied)continue;const r=anc[u]&~owned;if(!r)fund.push(u);else if(count(r)<=rem)live.push([u,r]);}
 if(fund.length>=need){if(c!==limit)throw Error("minimum");good.set(owned,fund);return;}
 if(fund.length+live.length<need)return;
 const payments=fund.concat(live.map(([u])=>u)),freq=new Uint16Array(512);
 for(const [,a] of live)for(let m=a;m;m&=m-1n)freq[(m&-m).toString(2).length-1]++;
 let j=0;for(let i=1;i<512;i++)if(freq[i]>freq[j])j=i;
 collect(owned|anc[j],denied,payments);collect(owned,denied|bits[j],payments);
}
function orderedAxes(S){
 const good=[];
 for(let a=0;a<9;a++)for(let b=0;b<9;b++)for(let c=0;c<9;c++){
  if(a===b||a===c||b===c)continue;
  const B=[a,b,c], m=(1<<a)|(1<<b)|(1<<c);
  const d=Array.from({length:8},(_,i)=>B.reduce((s,j,k)=>s|(((i>>k)&1)<<j),0));
  if([...S].every(u=>d.slice(0,d.indexOf(u&m)).every(v=>S.has((u&~m)|v))))good.push({B,m});
 }
 for(let i=0;i<good.length;i++)for(let j=i+1;j<good.length;j++)if(!(good[i].m&good[j].m))
 for(let k=j+1;k<good.length;k++)if((good[i].m|good[j].m|good[k].m)===511)return [good[i].B,good[j].B,good[k].B];
 return null;
}
collect(0n,0n,source);
const masks=new Set();let representable=[];
function drop(A){
 const key=A.join(",");if(A.filter(u=>row[u]).length===35){if(masks.has(key))return;
  masks.add(key);
  const axis=orderedAxes(new Set(A));if(axis)representable.push({A,axis});return;}
 for(const u of A)if(row[u]&&!A.some(v=>v!==u&&(u&v)===u))drop(A.filter(v=>v!==u));
}
for(const [Z,P] of good)drop(Array.from({length:512},(_,u)=>u).filter(u=>(Z&bits[u])||P.includes(u)));
console.log({nodes,classes:good.size,counts:[...good.values()].map(x=>x.length),masks:masks.size,representable});
```
