# Twelve adaptive literal Lucas queries are necessary and sufficient with one lie at width 64

Use the literal [Lucas membership model](https://github.com/eliottcassidy2000/math/blob/a25e2a413841964002236024294b8a73b1d3434a/research/lagrange-gilbreath-lucas-fiber-optimal-single-membership-reads.md): one query asks whether a specified nonzero pattern has charge one. Repeats are allowed and the table is fixed but one answer may be flipped. For the 121 width-64 tables, **12** adaptive queries are necessary and sufficient. This compares with 7 clean adaptive and [299 fixed with one lie](https://github.com/eliottcassidy2000/math/blob/c3d3996528c0e540811ab7b0e0f8fe43dddc9471/research/riemann-gilbreath-laminar-fixed-fault-budgets.md). The unconstrained transcript bound allows 11; the 182 different nontrivial literal yes-sets do not.

With one announced erasure and no lie the width-64 budget is **8**; with both one lie and one announced erasure it is **13**. More generally e announced erasures add exactly e to either of the clean and one-lie adaptive budgets. For the upper bound repeat an erased query. For the lower bound erase the first e reports, which tell the reader nothing about the table and leave the lie unused.

## Exact decision recurrence

At a node keep disjoint sets A (zero discrepancies) and B (exactly one discrepancy). If Q is the set of tables that truthfully answer yes, the yes children are
```
A_y = A ∩ Q
B_y = (B ∩ Q) ∪ (A ∖ Q)
```
and the no children replace Q by its complement. At most one candidate is a success; a depth with a larger candidate set succeeds iff some literal query has both child states successful.

With t future binary answers the necessary transcript bound is (t+1)|A|+|B|≤2^t, since each zero-discrepancy candidate generates t+1 distinct answer words (no wrong reply, or the unique wrong reply at each future index) and each one-discrepancy candidate generates one. A successful tree can be padded to full depth for this count. The restriction of a query to A∪B determines everything; equal or complementary restrictions need be tried only once. A constant restriction can be discarded because the adversary can answer truthfully and leave the state unchanged at depth t−1. Thus there is no heuristic pruning in the impossibility conclusion.

Build the literal query family directly from all zero-padded windows of each Lucas row j in [0,2P), where P is the least dyadic ≥s. This range contains every table by the [fiber theorem](https://github.com/eliottcassidy2000/math/blob/fe0457b4a673ffc991b2c832bfa314a011ec1bae/research/gilbreath-lucas-charge-exact-fiber-count-and-adaptive-bit.md). Keep distinct pattern sets as the candidate tables and distinct nonconstant membership columns as the queries. Enumerating representative distances beyond that range is unnecessary.

## Replay

The width-64 negative search uses 139 memoized branching states after cheap bounds, the positive search 601. Starting with every hidden table, the code then replays all 1,573 pairs of table and possible lie location (including no lie) against the constructed decision tree. It also verifies thirteen widths through 128. Optimally, widths 4/8/16/32/64/128 need 6/8/9/10/12/13 queries with a lie; the result is about the finite local tables, not the original prime-2 wall.

The [Colex-style Lucas fiber split](https://github.com/eliottcassidy2000/math/blob/fe0457b4a673ffc991b2c832bfa314a011ec1bae/research/gilbreath-lucas-charge-exact-fiber-count-and-adaptive-bit.md) says when a real extra bit is present. The [named Pell quota register](https://github.com/eliottcassidy2000/math/blob/69575f0c9093f5558806e26beadb4445cb6c59e3/research/weil-erdos367-pell-wing-logarithmic-quota-cutoff.md) suggests keeping the labels still eligible, rather than their count: the transcript bound uses cardinalities, but feasibility needs the actual two sets. The [Riesel guard topology](https://github.com/eliottcassidy2000/abstract-structures/blob/ab6c700142d1782a500a70a3782e4b7bfc752cc1/abstract-concepts/riesel-guard-coverage-one-sided-topology-and-towers.md) similarly distinguishes a one-sided physical read family from unrestricted subset queries; here that distinction costs one extra adaptive query above the sphere bound.

```js

function sets(s){
 const sig=(j)=>{const a=new Set();for(let k=0;k<j+s;k++){let w=0n;for(let i=0;i<s;i++)if(0<=k-i&&k-i<=j&&((k-i)&j)===k-i)w|=1n<<BigInt(i);if(w)a.add(w);}return a;};
 const T=new Map(),P=2**Math.ceil(Math.log2(s));
 for(let j=0;j<2*P;j++){const a=sig(j);T.set([...a].map(String).sort().join(","),a);}
 const U=[...T.values()],Q=new Map();
 for(let i=0;i<U.length;i++)for(const w of U[i])Q.set(w,(Q.get(w)||0n)|(1n<<BigInt(i)));
 let root=(1n<<BigInt(U.length))-1n; 
 return [[...new Set(Q.values())].filter(x=>x!==root),root,U.length];
}
const K=new Map();function pop(x){let v=K.get(x);if(v!==undefined)return v;let a=x,v0=0;while(a){a&=a-1n;v0++}if(K.size<8e5)K.set(x,v0);return v0;}
function solve(s,D){
 const [qs,root,n]=sets(s),mem=Array.from({length:D+1},()=>new Map());let nodes=0;
 function ok(a,b,t){
  if(pop(a|b)<=1)return true;
  if((t+1)*pop(a)+pop(b)>2**t || t===0)return false;
  let key=a|(b<<BigInt(n)), z=mem[t];if(z.has(key))return z.get(key)>=0;
  if(++nodes>200000)throw Error('cap');
  const plans=[], seen=new Set();
  for(let i=0;i<qs.length;i++){
   let q=qs[i],ay=a&q,by=b&q,an=a^ay,bn=b^by;
   const pair=ay|(by<<BigInt(n)); if(pair===0n||pair===key||seen.has(pair)||seen.has(pair^key))continue;seen.add(pair);
   const sy=t*pop(ay)+pop(by|an),sn=t*pop(an)+pop(bn|ay);
   const sc=Math.max(sy,sn);if(sc>2**(t-1))continue;
   plans.push([sc,i,ay,by|an,an,bn|ay,sy>=sn]);
  }
  plans.sort((a,b)=>a[0]-b[0]);
  for(let [sc,i,ay,by,an,bn,first]of plans){
   const pass=first?(ok(ay,by,t-1)&&ok(an,bn,t-1)):(ok(an,bn,t-1)&&ok(ay,by,t-1));if(pass){z.set(key,i);return true;}
  }
  z.set(key,-1);return false;
 }
 
 const pass=ok(root,0n,D);
 let replay=0;
 if(pass)for(let j=0;j<n;j++)for(let at=0;at<=D;at++){
  let a=root,b=0n,t=D,mark=1n<<BigInt(j);
  while(pop(a|b)>1){
   const i=mem[t].get(a|(b<<BigInt(n)));if(!(i>=0))throw Error("missing strategy");
   const q=qs[i];let yes=(q&mark)!==0n;if(at===D-t)yes=!yes;
   const v=yes?q:(root^q);
   b=(b&v)|(a&(root^v));a&=v;t--;
  }
  if((a|b)!==mark)throw Error("bad transcript");replay++;
 }
 return [pass,n,qs.length,nodes,replay];

}

const targets=[[2,2,3],[3,4,5],[4,5,6],[5,8,6],[8,12,8],[9,16,8],[16,27,9],[17,32,9],[32,58,10],[33,64,10],[64,121,12],[65,128,12],[128,248,13]];
for(const [s,n,d] of targets){
 const yes=solve(s,d),no=solve(s,d-1);
 if(yes[0]!==true||no[0]!==false||yes[1]!==n||yes[4]!==n*(d+1))throw Error([s,n,d,yes,no]);
 if(s===64)console.log({no,yes});
}
```
