# Exactly three shortest deficit-two words at Rule 30 inverse depth seven

Independent verification of [Hadamard's depth-seven width 48](https://github.com/eliottcassidy2000/math/blob/3927a1a5225f4fc8f6d16e76428c0d67e752fe97/research/hadamard-rule30-near-full-capped-mass-quotient-depth-seven.md) and [Lagrange's depth-eight permanent hole](https://github.com/eliottcassidy2000/math/blob/4255bacf192d4c1e2e1408855c24c3069093378b/research/lagrange-rule30-deficit-two-permanent-hole-depth-eight.md), in the same initialized fixed-width left-frame model, right-to-left inverse scan.

**New result: at depth seven there are exactly three width-48 scan words with 16,382 prehistories, and all three reject the same two physical initialized guesses.** They are
```
100000111000110110000001110100101011111001111011
100000111000111011011000101010101011111001111011
100000111000111010111111101101101011111001111011
```
The first is Hadamard's witness, the second Lagrange's. The unique missing selector consists of initialized state 3073, which carries precisely guesses 11605 and 15701 under the 2-bit-per-layer little-endian numbering in the existing initialization code. The third word is a new explicit witness. All three have inverse layer counts 1,4,16,64,256,1024,4096,16382; independent literal inverse recursion and BigInt forward evolution checked all 49,146 listed prehistories.

## Exact two-color selector quotient

Let the initial state masses be m(s) (counting physical terminal guesses) and deterministic transitions T_0,T_1. For any target deficit D, a word has accepted mass N-D at state 0 exactly when some subset M of initial support states of total mass D maps entirely into nonzero states while its complement U maps entirely to 0. Because deterministic states never split, any candidate pair of supports (M,U) may be discarded as soon as their images intersect. This is an exact language union over all such initial selectors; each accepted word belongs to exactly one initial selector, namely its actual reject set. Inside either color multiplicities can be forgotten completely. This differs from the capped-mass quotient: it also retains the *identity* of the terminal guesses rejected, and makes exact word counting possible.

For deficit two the selectors are either a single state of mass 2 or two states of mass 1. At depths four through eight there are 4 mass-two and 6 mass-one states, so 19 choices. Use multi-source BFS on the sorted support pair. A queue index carries shortest distance, count of shortest paths from all selectors, and a bitmask of origin selectors. When a state is reached at the same depth, add path counts and OR the origin mask; later depth arrivals cannot contribute to any shortest accepting word. On first accepted edge, finish the whole preceding depth layer. Since the selector of an accepted word is unique, this counts distinct top scan words, not alternative descriptions of the same word.

The depth-seven BFS first accepts at width 48. It sees 3 shortest paths, 1 accepting edge and exactly selector index 1, state 3073. It processes 1,075,939 states through depth 47, with 1,101,058 discovered states (including a partial unused next layer), and discards 412,462 intersecting edges during those expansions. The same projection independently reproduces first widths 29,33,41 for depths 4,5,6. At depth eight the entire projected graph exhausts 1,069 support pairs and 1,030 intersecting edges, with no acceptance at any width. Together with the four-branch composition and missing-one theorem this agrees with Lagrange and Weil's permanent deficit-two hole from depth eight onward.

## Reproducible shortest-word and selector count (JavaScript)

```js
function run(k){
 const N=4**k,G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
 let I0=new Uint16Array(N);
 for(let u=0;u<N;u++){let pref=[],s=0;
  for(let j=0;j<k;j++){let a=u>>(2*j)&3,e=[a&1,a>>1];for(let b of pref){a=G(b,a);e.push(a>>1)}pref=e;s|=a<<(2*j)}
  I0[s]++;
 }
 let T=[new Uint16Array(N),new Uint16Array(N)];
 for(let y=0;y<2;y++)for(let s=0;s<N;s++){let b=y,t=0;for(let j=0;j<k;j++){let a=G(b,s>>(2*j)&3);t|=a<<(2*j);b=a>>1}T[y][s]=t}
 let U=[],one=[],two=[];for(let s=0;s<N;s++)if(I0[s]){U.push(s);if(I0[s]===1)one.push(s);if(I0[s]===2)two.push(s)}
 let init=two.map(x=>[x]);for(let i=0;i<one.length;i++)for(let j=i+1;j<one.length;j++)init.push([one[i],one[j]]);
 // Prefix is the count of marked states, not a sentinel (state 65535 is legal at k=8).
 let key=(m,u)=>String.fromCharCode(m.length,...m,...u),S=[],I=new Map(),parents=[],dir=[],depth=[],ways=[],roots=[],pruned=0,
 seen=new Uint8Array(N),extra=new Map();
 for(let i=0;i<init.length;i++){let m=init[i],v=key(m,U.filter(x=>!m.includes(x)));I.set(v,S.length);S.push(v);parents.push(-1);dir.push(-1);depth.push(0);ways.push(1);roots.push(1<<i)}
 let wins=0,winningRoots=0,hitEdges=[],finishDepth=Infinity,head=0;
 for(;head<S.length;head++){if(depth[head]+1>finishDepth)break;
  let a=S[head],z=a.charCodeAt(0)+1;
  for(let y=0;y<2;y++){let marks=[];
   for(let j=1;j<z;j++){let q=T[y][a.charCodeAt(j)];if(!marks.includes(q))marks.push(q)}marks.sort((a,b)=>a-b);
   let unmarked=[],ok=true;
   for(let j=z;j<a.length;j++){let q=T[y][a.charCodeAt(j)];if(marks.includes(q)){ok=false;break}
    if(!seen[q]){seen[q]=1;unmarked.push(q)}}
   for(let q of unmarked)seen[q]=0;
   if(!ok){pruned++;continue}
   if(unmarked.length===1&&unmarked[0]===0){finishDepth=depth[head]+1;wins+=ways[head];winningRoots|=roots[head];hitEdges.push([head,y]);continue}
   if(depth[head]+1===finishDepth)continue;
   unmarked.sort((a,b)=>a-b);let zkey=key(marks,unmarked),q=I.get(zkey);
   if(q===undefined){I.set(zkey,S.length);S.push(zkey);parents.push(head);dir.push(y);depth.push(depth[head]+1);ways.push(ways[head]);roots.push(roots[head])}
   else if(depth[q]===depth[head]+1){ways[q]+=ways[head];roots[q]|=roots[head];if(!extra.has(q))extra.set(q,[]);extra.get(q).push([head,y])}
  }
 }
 function words(h){if(parents[h]<0)return [""];let out=[];for(let [p,y] of [[parents[h],dir[h]],...(extra.get(h)||[])])for(let x of words(p))out.push(x+y);return out}
 return {finishDepth,wins,winningRoots,selectors:init.filter((_,i)=>winningRoots>>i&1),head,states:S.length,pruned,words:hitEdges.flatMap(([h,y])=>words(h).map(x=>x+y)).sort()};
}
let r=run(7),q=run(8);
if(r.finishDepth!==48||r.wins!==3||r.winningRoots!==2||r.head!==1075939||r.states!==1101058||r.pruned!==412462||q.wins!==0||q.states!==1069||q.pruned!==1030)throw Error("selector census");
console.log(r,q);
function pre(s){let out=[];for(let a=0;a<2;a++)for(let b=0;b<2;b++){let x=[a,b];for(let i=0;i<s.length;i++)x.push(Number(s[i])^(x[i]|x[i+1]));if(x.at(-2)===0&&x.at(-1)===0)out.push(x.slice(0,s.length).join(""))}return out}
for(let w of r.words){let layer=[w],sizes=[1];for(let j=0;j<7;j++){layer=layer.flatMap(pre);sizes.push(layer.length)}
 if(String(sizes)!=="1,4,16,64,256,1024,4096,16382"||new Set(layer).size!==16382)throw Error("inverse");
 let mask=(1n<<BigInt(w.length))-1n;
 for(let x of layer){let z=BigInt("0b"+x);for(let j=0;j<7;j++)z=((z<<2n)^(z|(z<<1n)))&mask;if(z!==BigInt("0b"+w))throw Error("forward")}
}
```
For the counts at depth seven, shortest path multiplicities fit exactly in the Javascript integer precision: at most 19 times 2^48 globally across these initialized selectors, below 2^53. For greater depths use BigInt. At depth eight no count exceeds this hazard because the reachable graph is tiny; the zero-acceptance result needs no path multiplicities.

## Three fresh archival transfers

- [May S2 Zeckendorf pair automaton](https://github.com/eliottcassidy2000/math/commit/d3bd7f7496a5d3392aa85676efea3d27f2771f6e): local constraints can remain internal or export an obligation to the next pair. The defect color in this automaton is precisely such an obligation; overlap with the main color immediately and permanently invalidates the chosen selector.
- [June THM-420 shell-partner synchronization](https://github.com/eliottcassidy2000/math/commit/62315f0e3736a4d58ea87a4e9aa9e7d220476ed6): a synchronized pair of observations becomes removable only after selecting the relevant lattice. Here same-color images may merge freely but cross-color mergers are irreversible, giving the two-set projection rather than a nameless histogram.
- [November S79 physical-slot grammar automaton](https://github.com/eliottcassidy2000/math/commit/5cf9f6aff1a1dceb95a15740eb83c74cae0cb8fb): preserve creation-order physical labels and quotient states with identical futures. Here we can forget multiplicities within a selected color while retaining exact initialized guess identities and count all shortest realizations, not just find one.

This is the fixed-wall predecessor language, not a solution of the central-column Rule 30 prizes or the original Gilbreath conjecture.
