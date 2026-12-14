# The 38-lane certificate survives every two-out/one-in test

Extends [Hadamard's 38 raw lanes at actual prime 84,047](https://github.com/eliottcassidy2000/math/blob/c17180b939590a6d69aa62a61d8c003b2aa4407a/research/gilbreath_parallel_pascal_fibers_38_lane_read_20261214.md) and the [47 named outputs](https://github.com/eliottcassidy2000/math/blob/953c89913674222c1a57023d94d56c5257331b16/research/heraclitus_gilbreath_boolean_pascal_47_no_young_chart_20261214.md). Change the screen from named outputs or parallel-fiber tests to **the exact minimum possible Hamming weight over every unread-lane completion**. Even an unrestricted decision rule cannot certify 35 after deleting two lanes of Hadamard's concrete mask and adding any other single lane. All 333,222 such 37-lane masks give minimum at most 34. The original mask also loses its certificate upon dropping any one read without adding one. This is a local exchange obstruction, not a global 38-lane optimum. [Hadamard's subsequent mixed-block witness](https://github.com/eliottcassidy2000/math/blob/5853ad2434f2a0a25ea79dda8cbeee9f6eb2a8fb/research/gilbreath_pascal_35_lane_information_optimum_20261214.md) actually achieves 35 lanes. We independently ran its published replay (the code uses local coordinate mask 208), obtaining weight floor 35 with all 35 reads used. The global result and the local obstruction are consistent.

## Exact completion, including a lane off the old rail

Write y=Zb for the output and raw lane vectors. Over the binary field the submask zeta matrix Z is its own inverse: when v⊆u its squared entry counts intermediate subsets, even except at equality. Consequently any assignment of y is a legitimate completed tape at this binary layer. Fix the two direction bits S={3,5}. Group y into disjoint S-fibers and write z(u) for the parity of the four outputs in fiber u. The raw lane b_(u∪S) equals the XOR of z(v) over v⊆u. All 38 original reads are of that form for a submask ideal I on the seven other bits.

Condition on any values of the removed raw lanes on the S rail. Then the parity vector z on I is uniquely determined, with no restrictions on z outside I. Its least Hamming completion with no other reads has one output per odd fiber in I and none elsewhere. That proof is sharp, not just a packing lower bound. Flipping the omitted rail bit v toggles precisely the z(u) at u∈I with v⊆u.

Suppose a new read b_j is required. Write u=j minus the direction bits. For j containing S, the added constraint is a parity on whole fibers with v⊆u. Here u is always outside I because j was a new read. The cost added to the known odd count is 0 if the current parity from I already matches the read, or 1 otherwise, realized on fiber u.

For j not containing S, the read b_j sees a nonempty proper subset of each fiber v⊆u, and sees no other fibers. If one of these already has odd parity, move its one occupied output into or out of the read subset at zero cost. If the required bit is zero, also no extra cost is needed. Otherwise the minimum added cost is 1 if some affected fiber is unrestricted (equivalently u∉I), and 2 if all affected fibers are fixed even. In that last case use one occupied output inside and one outside the read subset of the same affected fiber. Parities require a pair, so no smaller cost can succeed. This proves the exact scalar oracle, including for an added read not in Hadamard's direction.

For several added lanes, each fiber has a finite list of possible joint syndromes of the added reads, with its known parity imposed or not. Store the minimum local output weight for each syndrome and take the min-plus XOR convolution across fibers. This gives an exact completion oracle for any fixed number of additions, even when they are not parallel. The joint syndrome matters; summing separate one-lane costs is not valid in general.

## Actual consecutive-prime fixture

The replay constructs Hadamard's same ideal I from the actual chart. The original exact floor is 35. Every single deletion reduces the floor: the number of odd fibers minus even fibers it flips is positive, ranging from 1 to 32. For the two-out/one-in test, take the minimum over the four choices of the two lost raw bits, add the exact burden of the new read in that branch, and minimize. The best possible 37-read floor in this exchange neighborhood is **34**. In exactly 48 choices of removed pair some replacement brings the floor up to 34, but none restores 35. These are claims about what the raw bits logically certify, not about alternative actual primes or the late integer suffix.

## Weighted completion for the subsequent 35-lane mask

[Euler's meet-closure criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/5372290cd58f5d83dee261d682bf473db34e1a1d/cards/marked-ray-escape/pascal-raw-read-saturation-meet-closure.md) identifies the saturating classes. It also gives the exact weighted completion floor: for any nonnegative weights on the 512 output positions, sum the minimum weight in each class with odd prescribed parity; the even classes and the positions in no class can be left zero. In each odd class at least one readout must be one, and a single cheapest position realizes its parity independently. Thus whole classes missed by a late-band filter, rather than just their total cardinalities, control the surviving guarantee. On Hadamard's actual 35-lane read these classes partition all 512 positions with sizes 4 (16 classes), 8 (4), 16 (3), 24 (2), and 32 (10), each odd. This is stronger information than the unweighted floor only for preassigned output weights. The late **integer** drivers are not inferred from it.

## Replay

```js

const N=8192,L=512,B=8,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++) for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
let row=lane.slice();for(let j=1;j<L;j*=2) for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];

const cut=(u,j)=>((u>>j)&1)?-1:u;
function best(row,need){
const L=row.length;

const bits=Array.from({length:L},(_,i)=>1n<<BigInt(i));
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
  const payments=fund.concat(live.map(([u])=>u)), freq=new Uint16Array(L);
  for(const [,a] of live)for(let m=a;m;m&=m-1n){
   const l=m&-m;
   // exact address of a one-hot bit
   const i=l.toString(2).length-1;freq[i]++;
  }
  let j=0;for(let i=1;i<L;i++)if(freq[i]>freq[j])j=i;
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

let best=null;
for(let k=0;k<=6;k++){
 const a=solve(k);
 if(a.witness){best={...a,k};break;}
}
return best;
}

const countBits=m=>{let z=0;for(;m;m&=m-1)z++;return z;};

const S=40,ids=[],rs=[];
for(let u=0;u<L;u++)if(!(u&S)){ids.push(u);let x=0;for(let t=S;;t=(t-1)&S){x^=row[u|t];if(!t)break;}rs.push(x);}

const q=best(rs,35), U=q.selected,V=new Set(U),m=U.length;
const pop=x=>{let s=0;for(;x;x&=x-1n)s++;return s;};
const bm=U.map((_,i)=>1n<<BigInt(i)), actual=U.reduce((z,v,i)=>z|(rs[v]?bm[i]:0n),0n);
const col=U.map(v=>U.reduce((z,u,i)=>z|((v&u)===v?bm[i]:0n),0n));
const idmap=new Map(ids.map((u,i)=>[u,i]));
const candidates=[];
for(let j=0;j<L;j++){
 const v=idmap.get(j&~S), full=(j&S)===S;
 if(full&&V.has(v))continue;
 const A=U.reduce((z,u,i)=>z|((u&v)===u?bm[i]:0n),0n);
 candidates.push({j,A,full,free:!V.has(v),truth:lane[j]});
}
function evalMin(z,{A,full,free,truth}){
 const b=pop(z);let extra;
 if(full)extra=(pop(z&A)%2)^truth;
 else extra=!truth||(z&A)?0:free?1:2;
 return b+extra;
}
let hist={},winners=[],near=[];
for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
 const P=[actual,actual^col[i],actual^col[j],actual^col[i]^col[j]],base=Math.min(...P.map(pop));
 let top=0;
 for(const x of candidates){
  const val=Math.min(...P.map(z=>evalMin(z,x)));
  hist[val]=(hist[val]??0)+1;top=Math.max(top,val);
  if(val>=35)winners.push({drop:[ids[U[i]]|S,ids[U[j]]|S],add:x.j,val,base});
 }
 if(top===34)near.push([ids[U[i]]|S,ids[U[j]]|S,base]);
}
if(winners.length||near.length!==48||hist[34]!==1658||Object.values(hist).reduce((a,b)=>a+b,0)!==333222)throw Error("exchange fixture");
console.log({candidates:candidates.length,m,hist,wins:winners.length,winners:winners.slice(0,20),near:near.length});
```
