# Recursive weighted tensor retains exactly the completion queries

**Literature scope (Dec 17, 2026).** This is an independent sixteen-runner route, not the reported case frontier. [Allikvere's October deposit](https://doi.org/10.5281/zenodo.23304361) reports sixteen runners using a relation-refined product bound and 59 other gates. [Silver's December release](https://github.com/silverdavi/lonely-runner/releases/tag/k18-v1.0.0) reports nineteen total runners, using 102 gates and a Lean spine with externally supplied frontier bounds and certificates. Neither input ledger is audited here. The 92 target refers only to the independent relaxation below; scope differs from those reports.

The [two-fast component bound](https://github.com/eliottcassidy2000/math/blob/a133c48f23fcb280abf5acfbe8b14b8754d0d0c9/research/gauss-lonely-runner-two-fast-component-bound.md) couples lap positions. [Erdős's five-half-lap cover](https://github.com/eliottcassidy2000/math/blob/729248b3eabf59c303823e1a88e2280926176cc3/research/lonely-runner-sixteen-five-half-lap-weighted-cover.md) couples observation bits. Combining them with the smallest runner kept in its own bin gives **R < 0.4400** with exact rational replay and the same flag setup. The log-product cap becomes **495.114** (rounded up), still 92 gates. These are counterexample-shape restrictions, not a clearance of a gate.

## What a block passes upward

Take a finite set T of marked times. A block of independent coordinates produces allowed pairs (S,w), where S is the exact union of bad marks and w is a product of normalized coordinate weights. Let C(R) be the largest weight of an outcome with S containing R (zero for no witness, weights nonnegative). For blocks with disjoint coordinate labels and no further constraints, the exact combine is

    C_AB(R) = max over U ⊆ R of C_A(U) C_B(R minus U).

One can allocate every requested mark to one block that hits it. Conversely, the two optimizing outcomes provide a joint witness because the blocks are independent. Thus this rank-decreasing subset recursion is a max-product tensor contraction; it is associative and retains the correlated marks, not just per-time scores. Moreover this profile is **the coarsest summary** that preserves the optimal full cover under every appended independent block: append the deterministic weight-one block with bad mask T minus R to read C(R) exactly. The upper-envelope quotient need not retain exact supports if one heavier outcome covers a superset. For example with two marks the outcomes {a}, {b} of weight one cannot replace {a,b} of weight one, although all singleton reads agree.

The replay uses exact-mask OR dynamic programming, which computes the equivalent completion profile at the queried residual set. It deliberately relaxes each unmarked speed bin to its most favorable coordinate weight. Every weight is at most one, so repeating a bin cannot improve a cover; unlimited distinct bins can only help a relaxed cover, and the unused slots receive normalized factor one. All arithmetic in its finite bank rounds upwards. Marked u and v boxes get a permissive union of their possible bits; the smallest speed l is constrained by both lap components, then split by its own exact mask bins. At true bin endpoints, the adjacent open-bin masks can only overcount genuinely bad marks because badness is strict. This combination uses the same phase information where it is needed without demanding a fully resolved fifteen-coordinate shape.

The recursive form is not [Kleene's second recursion theorem](https://math.berkeley.edu/~marks/notes/computability_notes_v1.pdf#page=32). Kleene can give the program a fixed-point index, but finite termination comes here from consuming a bin (or strictly splitting a bounded integer box), not from the fixed-point identity. The distinction is sharp for arbitrary computable refinement trees. Suppose a total computable test correctly classified whether a recursive binary tree had an infinite branch. A program transformation taking index e could output the singleton root if the test predicts that e has an infinite branch, and the entire unary ray otherwise. A Kleene fixed point computes a total tree membership program and contradicts the test. This says nothing about undecidability of Lonely Runner or its particular modular towers. It identifies the additional task: prove a well-founded rank or a finite arithmetic exclusion for the actual refining family.

A tensor shared across moduli has to condition on a common speed lift before applying the combine: otherwise the same coordinate can silently choose different digits in the two factors. This is the arithmetic analogue of keeping the physical lap in the two-fast calculation. The same method can be used for CRT banks by giving the local contraction the common speed residue as its boundary label.

## Replay (Node)

```js
const D=2560000n,cap=[4400n,10000n],lim=1536000;
const gt=([a,b],[c,d])=>a*d>b*c,mul=([a,b],[c,d])=>[a*c,b*d],pow=([a,b],n)=>[a**BigInt(n),b**BigInt(n)];
const mn=(x,y)=>gt(x,y)?y:x;
const phi=([a,b])=>[a*b**14n,(a+b)**15n];
const inv=[1n,14n],pref=mul([15n**15n,1n],pow(phi(inv),11)),bound=pow(cap,15);
function maxp(L,U){return phi(gt(L,inv)?L:gt(inv,U)?U:inv)}
const mx=(x,y)=>gt(x,y)?x:y;
function lapCap(A,B,C,E,withSlow){
 if(C===0n || (withSlow&&A===0n))return inv;
 const lo=[15n*D,16n*E],hi=[15n*D,16n*C],ranges=[];
 for(const [j,k] of withSlow?[[D,D],[A,B]]:[[D,D]]){
   const m=(15n*k+C)/(16n*C);
   if(m>200n)return inv;
   for(let i=0n;i<=m;i++)ranges.push([[(16n*i-1n)*D,16n*k],[(16n*i+1n)*D,16n*j]]);
 }
 ranges.sort((x,y)=>gt(x[0],y[0])?1:gt(y[0],x[0])?-1:0);
 let prob=[E,15n*D],cur=ranges[0];
 function read([l,r]){if(gt(l,hi)||gt(lo,r))return;if(l[0]<=0n){prob=inv;return;}prob=mx(prob,[l[1],16n*l[0]]);}
 for(const [l,r] of ranges.slice(1)){if(gt(l,cur[1])){read(cur);cur=[l,r]}else cur[1]=mx(cur[1],r);}
 read(cur);return prob;
}
const xs=[13n,15n,17n,19n,21n,23n,25n,27n,29n,31n,33n,41n,43n],full=(1<<xs.length)-1,S=10n**18n,[pn,pd]=phi(inv);
const cuts=[[0n,1n],[3n,5n]];
for(const x of xs)for(let k=0n;k<=x;k++)for(const s of [-1n,1n]){let t=[16n*k+s,8n*x];if(gt(t,cuts[0])&&gt(cuts[1],t))cuts.push(t);}
cuts.sort((a,b)=>gt(a,b)?1:gt(b,a)?-1:0);
const ed=cuts.filter((x,i)=>!i||gt(x,cuts[i-1]));
const bins=ed.slice(1).map((hi,i)=>{let lo=ed[i],[a,b]=[lo[0]*hi[1]+hi[0]*lo[1],2n*lo[1]*hi[1]],mask=0;
xs.forEach((x,j)=>{let z=x*a%(2n*b);if(8n*(z<b?z:2n*b-z)<b)mask|=1<<j;});
return {lo,hi,mask};});
function maskOf(L,U){let m=0;for(const {lo,hi,mask} of bins)if(!gt(lo,U)&&!gt(L,hi))m|=mask;return m;}
const cache=new Map();
function cover(V,target){
 if(!target)return S;
 let k=bins.findIndex(b=>gt(b.hi,V));if(k<0)k=bins.length-1;
 const key=k*(full+1)+target;if(cache.has(key))return cache.get(key);
 let dp=Array(full+1).fill(0n);dp[0]=S;
 for(let i=0;i<=k;i++){
  const {lo,hi,mask}=bins[i],z=mask&target;if(!z)continue;
  const [a,b]=maxp(lo,hi),wn=a*pd,wd=b*pn;
  for(let m=target;;m=(m-1)&target){let j=(dp[m]*wn+wd-1n)/wd;if(j>dp[m|z])dp[m|z]=j;if(!m)break;}
 }
 const out=dp[target];cache.set(key,out);return out;
}
let cells=0,leaf=0;
function f(a,b,c,d){
 if(c>b)return;d=Math.min(b,d); cells++;
 let A=BigInt(a),B=BigInt(b),C=BigInt(c),E=BigInt(d);
 let l1=[B,15n*D-2n*B];
 let r=A>0n?mn([E,A],[1n,1n]):[1n,1n];
 let [s,t]=r,h=7n*A>=D?2n:4n;
 let l2=[E*t,15n*D*t-2n*D*s-h*E*t];
 let low=mn(inv,mn(l1,l2));
 if(a>0&&c>0)low=mn(low,mn(lapCap(A,B,A,B,false),lapCap(A,B,C,E,true)));
 let upper=mul(pref,mul(maxp([A,D],[B,D]),mul(maxp([C,D],[E,D]),phi(low))));
 const marked=full&~(maskOf([A,D],[B,D])|maskOf([C,D],[E,D]));
 const pp=mul(pref,mul(maxp([A,D],[B,D]),maxp([C,D],[E,D])));
 if(gt(bound,upper)||bins.every(bin=>gt(bin.lo,low)||gt(bound,mul(pp,mul(phi(mn(low,bin.hi)),[cover([E,D],marked&~bin.mask),S]))))){leaf++;return;}
 if(b-a<=1&&d-c<=1)throw [a,b,c,d];
 if(b-a>=d-c){let m=(a+b)>>1;f(a,m,c,d);f(m,b,c,d)}
 else{let m=(c+d)>>1;f(a,b,c,m);f(a,b,m,d)}
}
f(0,lim,0,lim); console.log(cells,leaf);
```
