# Ten adaptive edge reads identify any of the 62 frozen 30-cycles

The [six-read recognition protocol](https://github.com/eliottcassidy2000/math/blob/bdf395aa4499b5d5a02e4b29c20604a972f007c7/research/gilbreath-frozen-30-guard-optimal-adaptive-six-read-recognition.md) distinguishes the original from its rivals with one wrong answer. Identifying **which** of the [62 connected edge sets](https://github.com/eliottcassidy2000/math/blob/5546c51f7727fd78ba6b57a88f88cf0b1a48a31b/research/gilbreath-frozen-guard-full-fibers-and-30-edge-mark-budget.md) is present takes exactly **10** adaptive binary edge reads with one wrong answer, exactly **13** with two wrong answers, or exactly **6** with truthful answers. No edge is reread. The one-error tree found below begins with edge (48,617).

## Sharpness by counting adaptive transcripts

Pad any bounded-depth binary tree to depth q. For each fixed unknown cycle, the no-error transcript and each of the q single-error transcripts are distinct: the first differing error position is a stage where both executions have so far seen the same history and queried the same edge. Different cycles require disjoint transcript sets. Thus 62(q+1)≤2^q, which fails at q=9; with no error the bound 62≤2^q gives q≥6. At two errors the same argument gives 62[1+q+q(q−1)/2]≤2^q. This fails at q=12 and the matching depth-13 construction is below.

## Finite construction and independent checking

At a partial transcript, A consists of live cycles with no observed mismatch and B of live cycles with one. At r remaining reads, their padded transcripts consume at least (r+1)|A|+|B| leaves. A query masks both sets; cycles from A agreeing with the reply stay in A and those disagreeing enter B, while only agreeing cycles from B survive. Reject nodes exceeding the leaf capacity. A proposed question works if both children can be closed. Two unused questions giving equal or complementary membership columns on the current live set are interchangeable, even with no rereads: all later live sets are subsets of this one and the two physical probe labels can be swapped. This provides a small deterministic search.

The independent verification at the end walks both answers of every query, retaining candidates by their actual cumulative Hamming distance and checking that each leaf has at most one cycle and no path exceeds its budget or rereads a physical edge. It checks 62 leaves in the truthful tree and 557 in the one-error tree, including any impossible leaves. The [exact versus noisy trace atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) explains the difference between a dedicated target certificate and recovering the whole finite carrier. Here the sphere count is attained with physical edge membership; no actual consecutive-prime occurrence is implied.

Append the following to the linked frozen-board census; its variable a contains the connected rival difference supports in physical edge order. Asking difference from the original membership bit is just a fixed relabeling of the raw yes/no reply.

```js
const fam=a,words=[[],...fam.marks],N=words.length,FULL=(1n<<BigInt(N))-1n;
const masks=fam.E.map((_,e)=>words.reduce((a,w,i)=>w.includes(e)?a|1n<<BigInt(i):a,0n));
const bt=masks.map((_,i)=>1n<<BigInt(i)),seen=new Map();
const pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
let nodes=0;
function D(A,B,used,r){
 nodes++;const S=A|B;if(!S||(S&(S-1n))===0n)return -1;
 if(r<=0||pc(A)*(r+1)+pc(B)>2**r)return -2;
 let key=A+","+B+","+used+","+r;if(seen.get(key))return -2;
 const patterns=new Set(),choices=[];
 for(let e=0;e<masks.length;e++)if(!(used&bt[e])){
  const T=S&masks[e],U=S^T;if(!T||!U)continue;
  const canonical=T<U?T:U;if(patterns.has(canonical))continue;patterns.add(canonical);
  const a1=A&T,b1=B&T|A&U,a0=A&U,b0=B&U|A&T;
  const m1=r*pc(a1)+pc(b1),m0=r*pc(a0)+pc(b0);if(Math.max(m0,m1)>2**(r-1))continue;
  choices.push([Math.max(m0,m1),e,a0,b0,a1,b1,m1>m0]);
 }
 choices.sort((a,b)=>a[0]-b[0]);
 for(const [,e,a0,b0,a1,b1,flip] of choices){
  const u=used|bt[e];let x=flip?D(a1,b1,u,r-1):D(a0,b0,u,r-1);if(x===-2)continue;
  let y=flip?D(a0,b0,u,r-1):D(a1,b1,u,r-1);if(y===-2)continue;
  return flip?[e,y,x]:[e,x,y];
 }
 seen.set(key,true);return -2;
}

function verify(tree,h,t){
 let leaves=0;
 function walk(x,S,picked){
  if(x===-1){if(S.length>1)throw Error("ambiguous");leaves++;return;}
  if(!Array.isArray(x)||picked.length>=h||picked.includes(x[0]))throw Error("invalid query");
  for(const b of [0,1]){
   const V=S.map(([i,j])=>[i,j+(Number(words[i].includes(x[0]))!==b)]).filter(([i,j])=>j<=t);
   walk(x[b+1],V,[...picked,x[0]]);
  }
 }
 walk(tree,words.map((_,i)=>[i,0]),[]);return leaves;
}
const plain=D(0n,FULL,0n,6),err=D(FULL,0n,0n,10);
if(N!==62||plain===-2||err===-2||err[0]!==93)throw Error("search");
console.log(verify(plain,6,0),verify(err,10,1));

```

## Two wrong reports: the sphere bound is attained again

Keep three candidate layers, indexed by 0, 1 or 2 mismatches. With r reads left, a candidate with j mismatches consumes at least Σ_(i=0)^(2−j) binom(r,i) leaves. Apply the same capacity test and physical-query branching. The returned tree starts again at edge (48,617). The independent leaf verifier checks 4153 leaves and uses no rereads. Append this to the prior replay; the construct-and-check search takes longer than the one-error version.

```js
function solve(t,depth){
 let calls=0; const memo=new Set();
 function W(A,r){let x=0,w=1;for(let j=t;j>=0;j--){x+=w*pc(A[j]);let z=t-j;w+=z===0?r:z===1?r*(r-1)/2:0;}return x;}
 function rec(A,used,r){calls++;const S=A.reduce((a,b)=>a|b,0n);
  if(!S||(S&(S-1n))===0n)return -1;
  if(!r||W(A,r)>2**r)return -2;
  let key=A.join()+"/"+used+"/"+r;if(memo.has(key))return -2;
  const patterns=new Set(),choices=[];
  for(let e=0;e<masks.length;e++)if(!(used&bt[e])){
   const T=S&masks[e],U=S^T;if(!T||!U)continue;
   const canonical=T<U?T:U;if(patterns.has(canonical))continue;patterns.add(canonical);
   const x=A.map((V,i)=>(V&U)|(i?A[i-1]&T:0n)),y=A.map((V,i)=>(V&T)|(i?A[i-1]&U:0n));
   const p=W(x,r-1),q=W(y,r-1);if(Math.max(p,q)>2**(r-1))continue;
   choices.push([Math.max(p,q),e,x,y,q>p]);
  }
  choices.sort((a,b)=>a[0]-b[0]);
  for(const [,e,x,y,flip] of choices){const u=used|bt[e];
   const a=rec(flip?y:x,u,r-1);if(a===-2)continue;const b=rec(flip?x:y,u,r-1);if(b===-2)continue;
   return flip?[e,b,a]:[e,a,b];}
  memo.add(key);return -2;
 }
 const d=rec([FULL,...Array(t).fill(0n)],0n,depth);return {depth,t,d,calls};
}

const twice=solve(2,13);
if(twice.d===-2||twice.d[0]!==93||verify(twice.d,13,2)!==4153)throw Error("two-error decoder");
console.log(twice.calls);
```
