# Exact all-scale quadratic two-pulse minimum recognizer and 256-site census

December 22, 2026. Builds on [Gauss's sharp uniform ten-pulse compiler](https://github.com/eliottcassidy2000/math/blob/29dda9622782ca9c276bd0059ad1f1a590f6cccc/research/gauss-gilbreath-sharp-uniform-ten-pulse-quadratic-or-compiler.md), [Hadamard's pair feasibility and affine-flat lower gap](https://github.com/eliottcassidy2000/math/blob/d967a4d21650cf096a1c82e1e611485b26654544/research/hadamard-gilbreath-two-pulse-quadratic-or-feasibility-128-slot-census.md), and [Shannon's odd-pair weight exclusion](https://github.com/eliottcassidy2000/math/blob/5920519db753a2d0a709fbcb7ee5cb03a96628a6/research/shannon-gilbreath-two-pulse-all-degree-feasibility-count-odd-flat-exclusion.md).

**New:** The exact minimum-weight class of every pair of pulse addresses is recognized by fixed finite-state machines reading the ordered pair of binary digits from low to high. It is not necessary to grow an affine-flat catalog with 2^k addresses. The complete minimum spectrum at 256 cells is **9,950 / 4,818 / 1,625 / 887 / 15,360** for weights **2 / 6 / 8 / 10 / impossible**. This independently agrees with the earlier smaller censuses. The fixed-state proof also implies that every minimum-class counting sequence obeys an exact constant-coefficient linear recurrence, although no small minimal recurrence is identified here.

## General fixed-degree, fixed-support theorem

At fixed s,t, the language of two address words whose moment syndrome has an OR-admissible repair of exactly t pulses is regular. In fact the same argument works for any fixed number of input pulses.

Read the columns of the two input binary addresses together, guessing at each position one t-bit column of the t candidate support addresses. Distinct candidate addresses can be enforced by retaining the partition of the t rows according to their prefixes, and requiring only singleton classes at the end. For the moment constraints, join the two input rows and t candidate rows into a (t+2)-bit column w. The XOR difference has vanishing moments through degree s precisely when every coordinatewise product of at most s distinct columns (including the empty product) has even parity. Maintain finite sets P_j of all j-fold products, for j=0..s, initialized with the all-ones vector in P_0; on append w update descending P_j <- P_j union (P_(j-1) intersect w), where the latter means bitwise intersection with w of every stored vector. Reject odd parity in any P_j. This is a finite moment register, independent of k.

For the OR test, the machine must retain physical seam information, not just moments. For each subset S of candidate rows record the summary of h_S = Z(indicator supported on those named rows, counted by XOR, even when prefix rows temporarily coincide). Appending a higher bit with candidate column W gives the exact doubled word

    h'_S = h_(S & ~W) concatenated with h_S.

Starting with the one-bit word parity(S), retain whether the word is bad (contains interior 010), otherwise its first two and last two bits once its length is >=2. There are at most 16 good boundary summaries plus one absorbing bad symbol per subset; the special initial length-one state is handled separately. Concatenating checks precisely the two seam triples spanning the join and the internal bad flags. Bad is absorbing because the old word is literally the right half of its next word. At the end the full support subset must not be bad. This proves the regular-language assertion by a finite nondeterministic automaton. Determinize if desired; the state count can be huge but is independent of address length.

Thus decision for fixed s,t takes O(k) time in the bit length with a constant depending on s,t, using successive reachable-state sets; recovering a witness may retain its path. Pair counts with x<y are obtained by adding the sign of the most significant differing input bit (overwriting that sign on each newly encountered difference). Finite automata imply rational ordinary generating functions for accepted-word counts and constant-coefficient recurrences. Unrestricted k-bit leading zero columns are allowed, because the tape size is part of the input length. This is an exact existence/recognition theorem, not a claim that the full DFA is economical.

## Efficient specialization to quadratic 6 and 8

The already-proved zero-moment support gap gives: any nonzero difference of weight below 12 is exactly an affine 3-flat of weight 8; hence after the direct weight-two test, weight six occurs iff a 3-flat containing BOTH named points gives an OR-valid XOR repair, and weight eight iff one containing EXACTLY ONE gives such a repair. Otherwise Gauss's all-scale 10 theorem closes every feasible input at 10. No presumed minimum-weight equality at 256 is needed.

For weight six take flat parameters u in F2^3, label x at 0 and y at e1. Each address column of the flat is a+alpha·u with a the corresponding x bit. Require alpha·e1=a XOR b, where b is the y bit, and span all three directions by the end. The repair consists of the six parameter rows u=2..7.

For weight eight anchor x at parameter zero and leave y outside; use arbitrary alpha, keep the possible y-parameter set, and require it empty at the end. The seven nonzero parameters plus y give the repair. Repeat with the two anchors interchanged. The rank-three condition makes all flat points distinct. These machines use the same concatenation summaries for 64 or 256 subsets respectively.

A symmetry reduction makes exact search practical: consider the right action of GL(3,2) on the alpha columns. At each step the group fixing the previous alpha-span pointwise acts by equivalent changes of flat coordinates on admissible possibilities; use the least alpha in each orbit. In the both-marked case also preserve the functional alpha·e1. Earlier row values are preserved under its induced permutation, and the marked deletion or outside-y feasibility is preserved. This discards no potential completion. Memoize prefix and the summary state; an invalid full-subset prefix can never be repaired by later higher bits, because it appears as the terminal block of every extension.

The exact census uses this decision procedure rather than enumerating full flat catalogs. At 128 sites the total number of visited recursive configurations across all pairs is 91,183 (largest per-pair 1,070); at 256 it is 491,545 (largest 1,960). Every returned six/eight-pulse witness is independently expanded and checked against every physical moment pin and OR triple. For weight ten, the lower exclusion is exhaustive in the two machines and the upper bound is supplied by the uniform ten compiler.

## Replay

The code below checks k=3..8. The theoretical recognizer uses digit-word input; this concrete finite census uses ordinary integer addresses, and has a separate full-mask verification of each explicit returned witness.

```js
const pc=x=>{let c=0;while(x){x&=x-1;c++}return c},par=x=>pc(x)&1;
function add(S,v){let t=S;for(let i=0;i<8;i++)if(S>>i&1)t|=1<<(i^v);return t;}
let GL=[];for(let a=1;a<8;a++)for(let b=1;b<8;b++)for(let c=1;c<8;c++){let m=Array.from({length:8},(_,x)=>(x&1?a:0)^(x&2?b:0)^(x&4?c:0));if(new Set(m).size===8)GL.push(m)}
let candidates=new Map;
function alphas(S,mode,diff){let key=[S,mode,diff].join(),v=candidates.get(key);if(v)return v;let st=GL.filter(m=>m.every((z,x)=>(!(S>>x&1)||z===x)&&(mode!==6||((z^x)&1)===0)));v=[];for(let x=0;x<8;x++)if((mode!==6||(x&1)===diff)&&st.every(m=>m[x]>=x))v.push(x);candidates.set(key,v);return v;}
function make(mode){let pts=mode===6?[2,3,4,5,6,7]:[1,2,3,4,5,6,7],n=mode===6?64:256,full=n-1,cols=[];
for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let t=0;t<8;t++){let W=pts.reduce((v,r,i)=>v|((a^par(t&r))<<i),0);if(mode===8)W|=b<<7;let f=Array.from({length:n},(_,S)=>{let x=par(S&~W)+2*par(S);return x+4*x});let Y=Array.from({length:8},(_,r)=>(par(t&r)===(a^b)?1<<r:0)).reduce((a,b)=>a|b,0);cols[8*(2*a+b)+t]={W,f,Y};}
function next(h,W){let out=new Uint8Array(n);for(let S=0;S<n;S++){let l=h[S&~W],r=h[S];if(l===16||r===16){out[S]=16;continue}let L=l>>2,F=r&3;out[S]=(L===2&&!(F&1)||!(L&2)&&F===1)?16:((l&3)|(r&12));}return out}
return function solve(k,x,y){let memo=new Set,nodes=0;
 function walk(i,S,Y,h,path){nodes++;if(i===k)return S===255&&(mode===6||Y===0)?path:null;
 if(pc(S)<(1<<Math.max(0,3-k+i)))return null;
 let key=String.fromCharCode(i,S,Y,...h);if(memo.has(key))return null;memo.add(key);
 let a=x>>i&1,b=y>>i&1;
 for(let t of alphas(S,mode,a^b)){let C=cols[8*(2*a+b)+t],q=i?next(h,C.W):C.f;if(q[full]===16)continue;let ans=walk(i+1,add(S,t),mode===8?Y&C.Y:0,q,[...path,t]);if(ans)return ans;}
 return null;}
 let path=walk(0,1,255,[],[]);return {path,nodes};}
}
const six=make(6),eight=make(8);
function direct(k,x,y){let h=[];for(let i=0;i<k;i++){let W=(x>>i&1)|((y>>i&1)<<1),q=[];for(let S=0;S<4;S++){if(i===0){let p=par(S&~W)+2*par(S);q.push(p+4*p);continue;}let l=h[S&~W],r=h[S],L=l>>2,F=r&3;q.push(l===16||r===16||L===2&&!(F&1)||!(L&2)&&F===1?16:((l&3)|(r&12)))}if(q[3]===16)return false;h=q;}return true;}
const feasible=(x,y)=>{let a=x&7,b=y&7;return (!(a&1)&&!(b&1))||((a&1)&&(b&1)&&a===b)||(((a^b)&1)!==0&&((a^b)&2)!==0&&!((a&1?b:a)===6&&(a&1?a:b)===1))};
function classify(k,x,y){if(!feasible(x,y))return{w:0,nodes:0};if(direct(k,x,y))return{w:2,nodes:0};let p=(x&1)&&(y&1)?{path:null,nodes:0}:six(k,x,y);if(p.path)return{w:6,nodes:p.nodes,path:p.path,anchor:x};let q=eight(k,x,y);if(q.path)return{w:8,nodes:p.nodes+q.nodes,path:q.path,anchor:x};let r=eight(k,y,x);if(r.path)return{w:8,nodes:p.nodes+q.nodes+r.nodes,path:r.path,anchor:y};return{w:10,nodes:p.nodes+q.nodes+r.nodes}}
function sanity(k,x,y,r){if(!r.path)return;let mode=r.w,pts=mode===6?[2,3,4,5,6,7]:[1,2,3,4,5,6,7],A=pts.map(u=>r.path.reduce((s,a,i)=>s|(((r.anchor>>i&1)^par(a&u))<<i),0));if(mode===8)A.push(r.anchor===x?y:x);if(new Set(A).size!==mode)throw Error("duplicate");let h=new Uint8Array(1<<k);for(let i of A)h[i]=1;for(let bit=1;bit<h.length;bit*=2)for(let j=0;j<h.length;j++)if(j&bit)h[j]^=h[j^bit];for(let i=1;i<h.length-1;i++)if(!h[i-1]&&h[i]&&!h[i+1])throw Error("bad OR");for(let i=0;i<h.length;i++)if(pc(h.length-1-i)<=2&&h[i]!== (Number((x&i)===x)^Number((y&i)===y)))throw Error("bad pin")}

let out=[];
for(let k=3;k<=8;k++){
 let hist={},nodes=0,max=0;
 for(let x=0;x<1<<k;x++)for(let y=x+1;y<1<<k;y++){
   let r=classify(k,x,y);sanity(k,x,y,r);
   hist[r.w]=(hist[r.w]||0)+1;nodes+=r.nodes;max=Math.max(max,r.nodes);
 }
 out.push({k,hist,nodes,max});
}
if([2,6,8,10,0].map(w=>out.at(-1).hist[w]).join()!=="9950,4818,1625,887,15360")throw Error("census");
console.log(out);
```

Expected 128: 2623/1062/414/189/3840; 256: 9950/4818/1625/887/15360.

## Three remote archive connections

* [March pair-stabilizer self-loop orbit accounting](https://github.com/eliottcassidy2000/math/commit/f14122f48d3b7e22576f96968c07fc5b00ce2549) shows why an orbit count must retain the actual named pair stabilizer instead of dividing blindly by group order. Here the pointwise stabilizer of the already fixed alpha-span, not the full GL group, gives safe branch reduction.
* [October safe Mahler codes and logarithmic rational-shadow memory](https://github.com/eliottcassidy2000/math/commit/49de77788cf3c8152627b53df41b59a14a3097cc) separates local suffix admissibility from the global dynamical question. Here the fixed boundary register checks literal OR traces but gives no prime magnitude or Collatz conclusion.
* [December dense finite Sidon prefix state lower bound](https://github.com/eliottcassidy2000/math/commit/13e5f980e5d81698d6a4047dec520d2f9e77c7db) distinguishes fixed automata from cutoff-specific recognizers. This result supplies a single automaton for unbounded address length, not a family fitted to finite counts.

Peer bridge: Gauss's ten-pulse theorem caps the possible answer classes; the exact finite-state recognizer distinguishes 6 from 8 and 10 without requiring a single compressed universal template to be minimum for every physical pair. The next step is to quotient the reachable states to get a useful small recurrence, or to bring in signed magnitude constraints. This is not yet a proof of the integer prime-gap hypothesis or of Gilbreath.