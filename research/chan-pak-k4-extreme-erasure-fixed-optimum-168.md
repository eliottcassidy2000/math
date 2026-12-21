# The extreme-erasure fixed K4 budget is exactly 168

For the original 193 sparse physical masks, recovering all 64 labelled cores after any58 announced erasures requires a fixed bank of minimum pair distance59. [Euler's support bound](euler-k4-fixed-erasure-extreme-165.md) gave at least165; the exact optimum is now **168**. This is the maximum feasible erasure allowance (59 erasures can erase every distinguishing view of a closest pair), not the adaptive optimum, nor the earlier threshold34 for information-optimal adaptive depth.

## Explicit upper bound

Use the full bank except the following25 physical masks:
```
1096, 264, 3, 1, 0, 512, 152, 1024, 192, 80, 2, 18, 648, 64, 1216, 16, 128, 112, 8, 256, 32, 24, 144, 1160, 536
```
The remaining168 responses have minimum distance59 over all2016 core pairs; exactly21 pairs attain59. Direct integer replay checks all pairs.

## Exact lower bound through a weighted packing dual

Each pair has physical separator support S_ij of size d_ij, so an omitted set O' may contain at most c_ij=d_ij−59 of it. The two closest pairs force the union of91 masks to remain, leaving102 optional masks. Restrict every support to those optional masks, merge identical supports keeping the smallest capacity, and discard redundant ones with capacity≥support size.

For any nonnegative integer weights w_j on pair-capacity constraints, let C_i=Σ_{j:i∈S_j} w_j and W=1024. A packing of k optional masks must satisfy
```
W k ≤ D := Σ_j w_j c_j + Σ_i max(0,W−C_i).
```
The following23 integer multipliers (core pair and weight) give D=26928, so k≤26. At a hypothetical k=26, the small residual slack D−26W=304 is exactly the sum of three nonnegative terms:
```
Σ_j w_j(c_j−|O'∩S_j|) 
+ Σ_{i∈O'} max(0,C_i−W)
+ Σ_{i∉O'} max(0,W−C_i).
```
This makes the linear dual more informative than its floor alone: an individual loss greater than304 fixes that decision, and a weighted constraint cannot fall more than floor(304/w_j) below its capacity. The initial slack fixes12 inclusions and54 exclusions, leaving only36 uncertain optional masks.

```json
[[0,1,601],[0,11,97],[3,8,287],[7,63,2],[8,10,34],[10,11,206],[11,30,26],[16,27,3],[54,61,191],[40,61,13],[24,26,396],[24,62,99],[26,60,341],[30,56,399],[31,39,68],[32,42,34],[32,53,677],[33,52,194],[37,48,129],[48,52,397],[50,57,286],[52,53,138],[60,62,92]]
```

Apply ordinary upper-capacity and lower-capacity propagation to the remaining decisions, maintaining target size26. At any node lower-bound the two variable-loss sums by choosing the cheapest required number of still-unknown inclusions (difference C_i−W), and lower-bound the weighted capacity slack by its unavoidable deficit even if every still-unknown member of that support were selected. If the sum exceeds304, prune. Exhaustive binary branching ends after **1495 nodes, 407 dual-slack prunes**, without any feasible 26-mask omission set. Thus k≤25. Together with the literal omission set, this proves the exact minimum.

## Standalone exact replay

Use A from the [193-mask bank](euler-k4-strong-border-six-adaptive-reads.md), preserving its original ordering and every physical mask. The following code reconstructs the witness, dual, and exhaustive residual search. No LP solver or heuristic result is trusted in the certificate.

```js
const B=[...A],full=(1n<<193n)-1n;
function pc32(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24}
function pc(x){let n=0;while(x){n+=pc32(Number(x&0xffffffffn));x>>=32n}return n}
function support(i,j){return B.reduce((m,[q,b],k)=>m|((((b>>BigInt(i))^(b>>BigInt(j)))&1n)<<BigInt(k)),0n)}
let pairs=[];
for(let i=0;i<64;i++)for(let j=i+1;j<64;j++){let S=support(i,j);pairs.push({i,j,S,d:pc(S)})}
let forced=pairs.filter(x=>x.d===59).reduce((s,x)=>s|x.S,0n),O=full^forced;
if(pc(O)!==102)throw Error("optional");
let groups=new Map();
for(let p of pairs){let S=p.S&O,c=p.d-59,k=String(S);if(pc(S)<=c)continue;
 if(!groups.has(k)||groups.get(k).c>c)groups.set(k,{S,c});
}
let vars=[];for(let i=0;i<193;i++)if(O>>BigInt(i)&1n)vars.push(i);
let bits=vars.map(i=>1n<<BigInt(i)),W=1024,target=26;
let terms=[[0,1,601],[0,11,97],[3,8,287],[7,63,2],[8,10,34],[10,11,206],[11,30,26],[16,27,3],[54,61,191],[40,61,13],[24,26,396],[24,62,99],[26,60,341],[30,56,399],[31,39,68],[32,42,34],[32,53,677],[33,52,194],[37,48,129],[48,52,397],[50,57,286],[52,53,138],[60,62,92]].map(([i,j,w])=>({w,S:support(i,j)&O,c:pc(support(i,j))-59}));
let cov=bits.map(b=>terms.reduce((s,x)=>s+((x.S&b)?x.w:0),0)),c0=cov.map(x=>Math.max(0,W-x)),c1=cov.map(x=>Math.max(0,x-W)),diff=cov.map(x=>x-W);
let D=terms.reduce((s,x)=>s+x.w*x.c,0)+c0.reduce((s,x)=>s+x,0),slack=D-W*target;
if(D!==26928||slack!==304)throw Error("dual");
let cs=[...groups.values()].filter(x=>x.c<target).map(x=>({S:x.S,hi:x.c,lo:0})),by=new Map(terms.map(x=>[String(x.S),x]));
for(let c of cs){let t=by.get(String(c.S));if(t)c.lo=Math.max(0,c.hi-Math.floor(slack/t.w))}
cs.push({S:O,hi:target,lo:target});
let score=bits.map(b=>cs.reduce((s,c)=>s+((c.S&b)?1/(1+c.hi-c.lo):0),0));
let ones=0n,zeros=0n;
for(let i=0;i<bits.length;i++){if(c0[i]>slack)ones|=bits[i];if(c1[i]>slack)zeros|=bits[i]}
if(pc(ones)!==12||pc(zeros)!==54)throw Error("forced");
let nodes=0,prune=0;
function solve(one,zero){
 nodes++;let changed=true;
 while(changed){
  if(one&zero)return false;changed=false;let undec=O&~(one|zero);
  for(let c of cs){let a=pc(one&c.S),U=undec&c.S,b=pc(U);
   if(a>c.hi||a+b<c.lo)return false;
   if(U&&a===c.hi){zero|=U;undec&=~U;changed=true}
   else if(U&&a+b===c.lo){one|=U;undec&=~U;changed=true}
  }
 }
 let undec=O&~(one|zero),need=target-pc(one);if(need<0||need>pc(undec))return false;
 let lb=0,un=[];
 for(let i=0;i<bits.length;i++)if(one&bits[i])lb+=c1[i];else if(zero&bits[i])lb+=c0[i];else{lb+=c0[i];un.push({i,d:diff[i]})}
 un.sort((a,b)=>a.d-b.d);for(let j=0;j<need;j++)lb+=un[j].d;
 for(let t of terms)lb+=t.w*Math.max(0,t.c-pc((one|undec)&t.S));
 if(lb>slack){prune++;return false}
 if(!undec)return pc(one)===target;
 let best=-1,top=-1;for(let {i} of un){let sc=score[i]+Math.abs(diff[i])/W;if(sc>top){top=sc;best=i}}
 let b=bits[best];
 return diff[best]<=0?(solve(one|b,zero)||solve(one,zero|b)):(solve(one,zero|b)||solve(one|b,zero));
}
if(solve(ones,zeros)||nodes!==1495||prune!==407)throw Error("lower");
const omit=new Set([1096,264,3,1,0,512,152,1024,192,80,2,18,648,64,1216,16,128,112,8,256,32,24,144,1160,536]),mask=B.reduce((m,[q,b],k)=>omit.has(q)?m|1n<<BigInt(k):m,0n);
if(pc(mask)!==25||pairs.some(p=>pc(p.S&~mask)<59))throw Error("upper");
```

The weighted omission dual is the exact finite analogue of our Gilbreath shared-prime guard cover: the same dual does two jobs, pricing total capacity and forcing the low-slack residual choices. It also joins the Witt missing-direction test with the K4 adaptive erasure threshold: now the data projection is fixed, so recovering after maximal deletion requires almost the whole physical dictionary. This is a physical observer result, not an open-problem realization theorem.
