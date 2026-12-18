# The gap-16 extremizer windows need exactly 22 named comparison cells

Use Fermat's [277 reflection-canonical extremizer tapes](https://github.com/eliottcassidy2000/math/blob/de1944825869b99ff7429a0ba59246e60206a0d9/research/data/fermat-gap16-391-extremizers.txt) and both orientations. Among their **6,204 distinct width-12 gap words**, the complete comparison signs determine the word. The exact number of fixed **individual comparison cells** required is **22**, and **610** labelled banks attain it. This sharpens [the seven-whole-row decoder](https://github.com/eliottcassidy2000/math/blob/9f8cd9455df259659a9da145b81e3ff52e31a445/research/fermat-gap16-extremal-window-sign-moment-decoder.md), whose cheaper whole-row bank reads 49 cells.

Index the 66 cells by flattening successive comparison rows in order, starting at 1. The forced cells are

    1, 2, 3, 9, 10, 11, 12, 21, 22, 30, 31, 38, 46, 51, 66.

One optimal bank adds

    4, 6, 7, 14, 19, 52, 56.

No pins, offset moments, or apex values are used to recover the word. Overlapping width-12 windows transports the constructive upper bound to longer windows in the same catalogue; the lower bound concerns precisely width 12. These wheel-admissible extremizers are not asserted to be prime runs.

## Finite exact certificate

For every pair of distinct words, form its nonempty difference mask: a bank separates this pair exactly when it hits the mask. A singleton mask forces its coordinate. There are 15 forced coordinates. Group words by their signatures on those coordinates: 6,082 classes, largest size 4. Only pairs inside a class still matter. They give 127 distinct difference masks; delete duplicates and any mask containing a smaller surviving mask. This leaves 51 constraints. The exact hitting-set recurrence costs seven more cells and returns 610 optimal seven-cell subsets after deduplicating orderings. Each forced coordinate is certified by a genuine pair differing nowhere else.

The recurrence chooses any remaining mask D. Every completion must choose some x∈D, and choosing x deletes precisely the constraints containing it. Thus memoizing by the residual constraint set gives both a rigorous lower bound and an optimal bank. The final replay counts the different labelled banks without dividing by reflections.

~~~js
// The argument F is the text at the pinned 277-tape data link above.
function run(F){
 const W=F.trim().split("\n").filter(x=>x[0]!="#"),T=new Set;
 for(const a of W)for(const g of [a,[...a].reverse().join("")])
   for(let i=0;i+12<=g.length;i++)T.add(g.slice(i,i+12));
 const words=[...T],bits=Array.from({length:66},(_,j)=>1n<<BigInt(j));
 function sig(g){
  let a=[...g].map(Number),P=0n,N=0n,k=0;
  while(a.length>1){let z=[];for(let j=1;j<a.length;j++){
   let d=a[j]-a[j-1];if(d>0)P|=bits[k];if(d<0)N|=bits[k];k++;z.push(Math.abs(d));
  }a=z;}return [P,N];
 }
 const S=words.map(sig);let force=0n;
 for(let i=0;i<S.length;i++)for(let j=0;j<i;j++){
  const v=(S[i][0]^S[j][0])|(S[i][1]^S[j][1]);
  if(!v)throw Error("nonunique full signature");if(!(v&(v-1n)))force|=v;
 }
 const bags=new Map;for(let i=0;i<S.length;i++){
  const k=[S[i][0]&force,S[i][1]&force].join(",");
  if(!bags.has(k))bags.set(k,[]);bags.get(k).push(i);
 }
 const F1=new Set;for(const J of bags.values())for(let i=0;i<J.length;i++)for(let j=0;j<i;j++){
  const [a,b]=[S[J[i]],S[J[j]]];F1.add(((a[0]^b[0])|(a[1]^b[1])).toString());
 }
 const pc=x=>{let j=0;for(;x;x&=x-1n)j++;return j;};
 const L=[];for(const a of [...F1].map(BigInt).sort((a,b)=>pc(a)-pc(b)))
  if(!L.some(b=>(a&b)===b))L.push(a);
 const B=L.map(y=>bits.map((b,j)=>y&b?j:-1).filter(j=>j>=0));
 const C=bits.map(b=>L.reduce((z,v,i)=>v&b?z|(1n<<BigInt(i)):z,0n));
 const K=L.map((_,i)=>1n<<BigInt(i)),M=new Map;
 function f(R){
  if(!R)return 0;if(M.has(R))return M.get(R);
  const a=B.filter((_,i)=>R&K[i]).reduce((u,v)=>u.length<v.length?u:v);
  let n=67;for(const k of a)n=Math.min(n,1+f(R&~C[k]));M.set(R,n);return n;
 }
 const full=(1n<<BigInt(L.length))-1n,best=f(full),banks=new Set;
 function trace(R,S){
  if(!R){banks.add(S.toString());return;}
  for(const k of B.find((_,i)=>R&K[i]))if(f(R)===1+f(R&~C[k]))trace(R&~C[k],S|bits[k]);
 }
 trace(full,0n);
 const sample=bits.map((b,i)=>(b&(force|BigInt([...banks][0])))?i+1:0).filter(Boolean);
 const ans=[S.length,pc(force),bags.size,F1.size,L.length,best,banks.size];
 if(ans.join()!=="6204,15,6082,127,51,7,610")throw Error(ans);
 return {ans,sample};
}
~~~
