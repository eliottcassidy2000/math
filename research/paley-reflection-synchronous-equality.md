# Seven synchronous adaptive probes compare two reflected addresses at Paley(131)

[Gauss's reflected Paley reader](https://github.com/eliottcassidy2000/math/commit/83dcfe641de9e91856d1c790b66c2e50561e7b99) encodes the squared address \(A\) by \(\chi(t^2-A)\). [The adaptive identification tree](https://github.com/eliottcassidy2000/math/commit/0f8c18751a31edfbba3c64539021f5b8800ebc6b) recovers **one** address in seven probes at 131. This note compares **two** unknown addresses using the **same** offset for both endpoints at every step. The signs can be chosen independently by an adversary wherever an actual value is zero; the zeros are not flagged.

**The optimum at 131 is seven synchronous queries.** A verified strategy tests all \(66^2=4{,}356\) ordered address pairs and their 4,574 allowable adaptive transcripts. More generally for \(q\ge11\) odd, the worst-case equality depth is \(\log_2((q+1)/2)+O(1)\). This verifies a supplied marked midpoint relation modulo collisions, not a mechanism forcing a progression in a dense set.

## The first disagreement identifies the only possible equal address

While both answers agree at all queries, their candidate sets are the same set \(S\). At offset \(t\) let \(P_t,M_t\) be the compatible sets for the displayed plus and minus signs. The intersection is the unique possible erased address \(E=t^2\).

* On agreement, continue with \(S\cap P_t\) or \(S\cap M_t\).
* On disagreement, reject immediately if \(E\notin S\). Otherwise equality can mean only that both addresses are \(E\). The two remaining candidate sets together have union \(S\). Choose a small bank of offsets at which \(E\) has a known nonzero sign and every address in \(S\setminus\{E\}\) has an opposite **nonzero** sign at least once. Reject as soon as either display disagrees with \(E\)'s known sign; accept only if both match throughout.

This bank is an ordinary set cover of \(S\setminus\{E\}\). Crucially, an erased sign at a *competing address* cannot count as a covering hit. The cover is also optimal for the disagreement state: on the transcript with both endpoints equal to \(E\), all later non-erased target answers are known in advance. Any competitor in either endpoint not excluded by a robust opposite sign still shares that transcript. A query at \(E\)'s own erased offset cannot exclude any competitor against all fillings: it may be repeated, but the branch with the initial opposite signs repeated is always available to both \(E\)'s, and every competing address in its currently assigned endpoint remains compatible there. Thus an optimal check after disagreement is precisely a cover by offsets other than the erased one.

It follows that on a common candidate set \(S\) a depth-\(d\) comparison splits just like identification, with one additional condition: whenever the selected query erases an address in \(S\), the corresponding cover must fit in the remaining \(d-1\) steps. This is why running both independent identification trees is unnecessary.

## Lower bound and asymptotic upper bound

Consider equal pairs and adversarial transcripts that always choose the same displayed sign for the two endpoints. An accepting leaf cannot support two distinct addresses on such a transcript, or the unequal pair formed from them gives the same transcript. Agreement branches are binary, so every strategy has depth at least \(\lceil\log_2 N\rceil\), where \(N=(q+1)/2\).

For the upper bound, follow the balanced adaptive identification tree until its first disagreement. The identification estimate has the form
\[
 \sqrt{|S_k|}\le \alpha_q^k\sqrt N+O(1),\qquad
 \alpha_q=2^{-1/2}(1+O(q^{-1/4})),
\]
uniformly for \(k\le\lceil\log_2N\rceil+O(1)\). In this range it gives \(|S_k|=O(N2^{-k}+1)\). For a known \(E\), the [elliptic distance bound](https://github.com/eliottcassidy2000/math/commit/83dcfe641de9e91856d1c790b66c2e50561e7b99) makes each competitor separable by at least a \(1/2-O(q^{-1/2})\) fraction of offsets. Greedy covering therefore handles \(s\) competitors in \(\log_2(s+1)+O(1)\) offsets uniformly: each step leaves at most a \(1/2+O(q^{-1/2})\) fraction, and \(q^{-1/2}\log q\) is bounded. If disagreement comes after \(k\) agreement steps, the switch costs \(1+\log_2(|S_k|)+O(1)\), so the entire path still costs \(\log_2 N+O(1)\). If no disagreement occurs, the original identification search finishes the test.

## The Paley(131) certificate

The root uses offset 1. If its two displayed answers disagree, the only possible equal address is 1; offsets \(11,2,15,3\) jointly check that address against all other 65 addresses by robust opposing signs. On agreement the strategy uses the verified recursion below. There are 67 internal equal-response tree nodes and the longest total path, including any final cover, is seven.

This differs from [the eight-probe nonadaptive optimum under adversarial filling](https://github.com/eliottcassidy2000/math/commit/af50d67eda910552aebf614e09cf3a5c9bb7bdf4) and [the seven-probe fixed bank with observed or programmed zero signs](https://github.com/eliottcassidy2000/math/commit/6ec07e5fa3d85936d7d50a0d0203c4ae76f8520a). For a nonadaptive shared bank in the adversarial model, disjoint compatible code subcubes are necessary for equality as well as identification: an intersecting pair gives a false equal transcript. In contrast, the present adaptive check never sees the zero flags and does not require control of the two fills.

Archive cues: [the grouped-triple one-lie decoder](https://github.com/eliottcassidy2000/math/commit/2aa832a035fd47d3d38ab1e57df20292ff0f1217) suggested replaying every adversarial transcript, [the strict Gold boundary trees](https://github.com/eliottcassidy2000/math/commit/ee574bd628c2a1e216e979ce4320620b25b6439c) suggested switching certificates at the first differing branch, and [the March recursive tiling skip](https://github.com/eliottcassidy2000/math/commit/1b6e92953c363990d65358caa2bfe45922ec6a4b) suggested accounting for the remaining depth rather than combining two independent trees.

```js
const rg=n=>Array.from({length:n},(_,i)=>i),pop=S=>{let n=0;while(S){S&=S-1n;n++}return n};
const q=131,N=(q+1)>>1,B=rg(N).map(i=>1n<<BigInt(i)),ALL=(1n<<BigInt(N))-1n;
const C=Array(q).fill(-1);C[0]=0;for(let i=1;i<N;i++)C[i*i%q]=1;
const BQ=rg(N).map(t=>{let P=0n,M=0n;for(let i=0;i<N;i++){
 const z=C[(t*t-i*i+q*q)%q];if(z>=0)P|=B[i];if(z<=0)M|=B[i];
}return [P,M]});
const cov=rg(N).map(e=>BQ.map(([P,M],t)=>t===e?0n:(P&B[e]?M:P)&~B[t]));
let calls=0;const known=new Map();
function cover(e,S,d){
 if(!S)return [];if(!d)return null;
 let key=e+"/"+S+"/"+d;if(known.has(key))return known.get(key);
 const A=cov[e].map((T,t)=>[t,S&T]).filter(x=>x[1]);
 A.sort((a,b)=>pop(b[1])-pop(a[1]));
 if(A[0]?.[1]===S){known.set(key,[A[0][0]]);return [A[0][0]];}
 if(d===1||!A.length||pop(A[0][1])*d<pop(S)){known.set(key,null);return null;}
 let pivot=[];
 for(let x=S;x;x&=x-1n){
  const b=x&-x, V=A.filter(a=>a[1]&b);
  if(!pivot.length||V.length<pivot.length)pivot=V;
  if(V.length<=1)break;
 }
 for(const [t,T] of pivot){
  const R=cover(e,S^T,d-1);if(R!==null){known.set(key,[t,...R]);return [t,...R];}
 }
 known.set(key,null);return null;
}
const seen=new Map(),tree=new Map();
function solve(S,d){
 const s=pop(S);if(s<=1)return true;if(s>2**d||!d)return false;
 const key=S+"/"+d;if(seen.has(key))return seen.get(key);calls++;
 const A=rg(N).map(t=>[t,S&BQ[t][0],S&BQ[t][1]]);
 A.sort((a,b)=>Math.max(pop(a[1]),pop(a[2]))-Math.max(pop(b[1]),pop(b[2])));
 for(const [t,X,Y] of A){
  if(X===S||Y===S||pop(X)>2**(d-1)||pop(Y)>2**(d-1))continue;
  const bank=S&B[t]?cover(t,S^B[t],d-1):[];
  if(bank===null)continue;
  if(solve(X,d-1)&&solve(Y,d-1)){tree.set(key,[t,bank]);seen.set(key,true);return true;}
 }
 seen.set(key,false);return false;
}
function verify(S,d){
 if(pop(S)<=1)return 0;
 const [t,bank]=tree.get(S+"/"+d),[P,M]=BQ[t];
 if(bank.length>d-1)throw Error("too long");
 if(S&B[t]){
  let T=S^B[t];for(const x of bank)T&=~cov[t][x];
  if(T)throw Error("bad cover");
 }
 return 1+verify(S&P,d-1)+verify(S&M,d-1);
}
const good=solve(ALL,7);
console.log({good,calls,singleCoverStates:known.size,internalNodes:good?verify(ALL,7):0,root:tree.get(ALL+"/7")});

const opts=(t,x)=>{const [P,M]=BQ[t];return [...(P&B[x]?[1]:[]),...(M&B[x]?[-1]:[])]};
let outcomes=0,longest=0;
function actual(x,y,S,d,used){
 if(pop(S)<=1){if(x!==y)throw Error("false equal");outcomes++;longest=Math.max(longest,used);return;}
 const [t,bank]=tree.get(S+"/"+d);
 for(const u of opts(t,x))for(const v of opts(t,y)){
  if(u===v)actual(x,y,S&BQ[t][u===1?0:1],d-1,used+1);
  else if(!(S&B[t])){
   if(x===y)throw Error("false unequal");outcomes++;longest=Math.max(longest,used+1);
  }else{
   function follow(j){
    if(j===bank.length){if(x!==y)throw Error("false equal in repair");outcomes++;longest=Math.max(longest,used+1+j);return;}
    const k=bank[j],E=opts(k,t);if(E.length!==1)throw Error("target erasure");
    for(const a of opts(k,x))for(const b of opts(k,y)){
     if(a===E[0]&&b===E[0])follow(j+1);
     else {if(x===y)throw Error("false unequal");outcomes++;longest=Math.max(longest,used+2+j);}
    }
   }
   follow(0);
  }
 }
}
if(!good)throw Error("comparison failed");
for(let x=0;x<N;x++)for(let y=0;y<N;y++)actual(x,y,ALL,7,0);
if(verify(ALL,7)!==67||longest!==7)throw Error("unexpected");
console.log({pairs:N*N,outcomes,longest});
```
