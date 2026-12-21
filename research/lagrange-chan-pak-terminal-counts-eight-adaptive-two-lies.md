# Eight adaptive reads are optimal for two wrong terminal counts

The [nine-read policy](https://github.com/eliottcassidy2000/math/blob/28e2490f931605ad25aee0453e2b5e7897ebdee7/research/heraclitus-chan-pak-two-wrong-terminal-counts-nine-adaptive.md) left an 8–9 gap for the full integral register F(w)=aQ(w)+b floor(w/2)+c_(w mod 2). **Eight is exact** at every reduced chain width n≥86. The fixed optimum remains ten. The policy does not require the integral register to be realized by a terminal tournament. Each report may be wrong by an arbitrary integer amount; the bound is for two wrong reports total, no physical rereads.

The atlas mechanism is the [marked matrix-halves continuation card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): recognize an entire parity continuation function, not just its one current value.

## A balanced six-read opening

For a width n take w=2^(n−1)+2^j+e with e=0,1 and j=2,…,n−3. In each parity the Q heights differ from the baseline by (1−e/2)2^(j−1)−2^(n−3−j), giving a strictly concave graph in the horizontal coordinate x=2^(j−1). Its j,k secant slope is 1−e/2+2^(n−2−j−k). Read three even exponents (2,3,5) and three odd exponents (9,10,12). Every even secant here is strictly steeper than every odd secant. Thus every four opening rows recover the register: a 3+1 selection uses noncollinearity, and a 2+2 selection uses the different secants. This is the four-coordinate readout invariant from [Euclid's fixed-bank result](https://github.com/eliottcassidy2000/math/blob/93894a0d75e47abd7ae8b534d00e7cd5e4eb184d/research/euclid-chan-pak-terminal-register-exact-noisy-probe-budgets.md), used for a different opening and decision criterion.

Enumerate all registers consistent with at least four opening reports by interpolating the fifteen possible four-subsets and rejecting nonintegral solutions. The list has at most fifteen entries. If one fits all six, it is the only candidate. Otherwise at most one candidate D fits five, since two five-match sets intersect in at least four positions. Every other candidate has already used both permitted errors.

A generic query in one parity distinguishes every pair of candidates with distinct functions on that parity. Indeed a nonzero difference of the form aQ+bx+c_e has at most two zeros in that parity's probe pool, by strict concavity or affinity. There is a smaller bound than excluding two roots per candidate pair. Assign each candidate one four-subset of the opening it matches; the assigned subsets are distinct, since each determines the register. Two candidates with distinct functions on parity e have already consumed one potential zero at every common assigned opening probe of parity e. If their common subset contains all three e-probes, their e-functions are identical and need no separation. Over the full palette of fifteen four-subsets the bound on the number of **unused** forbidden e-probes is therefore

    2·binom(15,2) − 3·binom(10,2) + binom(3,2) = 78.

Each of the three opening probes of that parity belongs to ten four-subsets; the final +3 corrects pairs sharing all three e-probes, which subtract three instead of two but need no exclusion. Any sublist can only lower the sum of nonnegative pair bounds. So the pool of n−4≥82 probes suffices after removing the three used probes.

## Two final reads

If there is no candidate D with one allowance left, all surviving candidates are now truthful. A generic even query followed by a generic odd query identifies them: after the first, all survivors have the same even function; two registers agreeing as functions on both parities are equal.

Otherwise D matches all three reports in one parity and just two in the other. Call the latter parity b. Make query seven generic on b.

There is one crucial collision rule. If two distinct candidates have identical functions on b, then they must fit **all three** opening reports on b. They differ just in the opposite constant, so their sets of matching opposite-parity opening reports are disjoint. If their common b-function matched only zero, one or two of its reports, they would each need at least two opposite matches, impossible in three positions. It follows that D is alone in its b-function class. It also follows that any nonsingleton b-function class has the slope coordinates of the unique triple fitting the three b-opening reports, which cannot share D's slope coordinates: if its slopes agreed with D, a shared b-match would force their same b constant and then D would fit all three.

Now inspect answer seven:

- If it agrees with D, no other candidate can give that answer, and we are done. If it agrees with no exhausted candidate, only D can survive any legal report history.
- Otherwise it selects one b-function class of exhausted candidates, and D would now have spent its last mistake. If the class is a singleton, an eighth b-query distinguishes that candidate from D. If the class is nonsingleton, query the opposite parity, separating their distinct opposite constants and D's different slope.

All decisions now involve truthful answers. When reusing parity b at the eighth query there are only two candidates, so the four previously used positions do not threaten the pool bound. In the other cases at most three queries have been used on the final parity. This proves the upper bound.

For completeness the [eight-read lower bound](https://github.com/eliottcassidy2000/math/blob/93894a0d75e47abd7ae8b534d00e7cd5e4eb184d/research/euclid-chan-pak-terminal-register-exact-noisy-probe-budgets.md) follows by answering zero for the first five attempts. A nonzero integer register in the common kernel of the first three queries disagrees with at most two of those reports. If only two queries remain, answer truthfully for the nonzero register there; the zero register also disagrees on at most two. This argument allows adaptive queries and makes eight necessary.

## Exact replay

The code computes each Q literally from the inversion word, interpolates the integral register by determinants, and checks the policy on 2,368 sample state/fault combinations (all fault placements for each of 64 sampled registers, with nonzero integer offsets). The argument above, not this sample, handles arbitrary offsets.

```js
const n=86,B=1n<<BigInt(n-1);
function Q(w){let z=0n;for(let j=1;j<n;j++)if((w>>BigInt(j))&1n)
 for(let i=0;i<j;i++)if(!((w>>BigInt(i))&1n))z+=1n<<BigInt(Math.max(0,j-i-2));return z}
const pool=[[],[]], M=new Map;
for(let e=0;e<2;e++)for(let j=2;j<=n-3;j++){let w=B+(1n<<BigInt(j))+BigInt(e);pool[e].push(w);M.set(w,[Q(w),w>>1n,1n-BigInt(e),BigInt(e)])}
const dot=(r,w)=>M.get(w).reduce((z,v,i)=>z+v*r[i],0n),key=r=>r.join(",");
function det(a){if(a.length===1)return a[0][0];return a[0].reduce((s,v,i)=>s+(i%2?-v:v)*det(a.slice(1).map(r=>r.filter((_,j)=>i!==j))),0n)}
function decode(truth, faults){
 const asked=[],Y=[], used=new Set;
 function read(w){if(used.has(w))throw Error("reread");used.add(w);asked.push(w);const y=dot(truth,w)+(faults[asked.length]??0n);Y.push(y);return y}
 for(const [e,J] of [[0,[2,3,5]],[1,[9,10,12]]])for(const j of J)read(pool[e][j-2]);
 const cand=new Map;
 for(let m=0;m<64;m++){
  const I=Array.from({length:6},(_,i)=>i).filter(i=>m>>i&1);if(I.length!==4)continue;
  const A=I.map(i=>M.get(asked[i])), d=det(A);if(!d)throw Error("singular opening");
  const V=Array.from({length:4},(_,c)=>det(A.map((r,i)=>r.map((x,j)=>j===c?Y[I[i]]:x))));
  if(V.some(v=>v%d))continue;
  const R=V.map(v=>v/d),loss=asked.filter((w,i)=>dot(R,w)!==Y[i]).length;
  if(loss<=2)cand.set(key(R),{R,loss});
 }
 const C=[...cand.values()],dirty=C.filter(x=>x.loss<2);
 if(dirty.length>1)throw Error("unseparated");if(C.length===1)return [C[0].R,6];
 const type=(R,e)=>[R[0],R[1],R[2+e]].join(",");
 function generic(e,T){return pool[e].find(w=>!used.has(w)&&T.every((x,i)=>T.slice(0,i).every(y=>type(x.R,e)===type(y.R,e)||dot(x.R,w)!==dot(y.R,w))))}
 function next(e,T){let w=generic(e,T);if(w===undefined)throw Error("pool");let v=read(w);return T.filter(x=>dot(x.R,w)===v)}
 if(!dirty.length){let A=next(0,C);A=next(1,A);if(A.length!==1)throw Error("clean branch");return [A[0].R,8]}
 const D=dirty[0],e=asked.findIndex((w,i)=>dot(D.R,w)!==Y[i])>=3?1:0;
 const hit=next(e,C);
 if(hit.includes(D)||hit.length===0)return [D.R,7];
 const group=hit.concat(D);
 const ee=hit.length>1?1-e:type(hit[0].R,e)===type(D.R,e)?1-e:e;
 const A=next(ee,group);if(A.length!==1)throw Error("dirty branch");return [A[0].R,8]
}
let seed=418;const rng=()=>((seed=(seed*1664525+1013904223)>>>0)%101)-50;
let max=0,tests=0;for(let i=0;i<64;i++){
 const R=Array.from({length:4},()=>BigInt(rng()));
 const Q0=pool[0][0],Q1=pool[1][7];
 for(let a=0;a<=8;a++)for(let b=a+1;b<=9;b++){
   if(a>0&&b===9)continue;
   let F={};if(a)F[a]=BigInt(rng()||1);if(b<=8)F[b]=BigInt(rng()||1);
   const [got,c]=decode(R,F);if(key(got)!==key(R))throw Error("wrong");max=Math.max(max,c);tests++;
 }
}
console.log({max,tests});
```
