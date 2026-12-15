# The opposite phase at a power-of-two cap: exact shortest-word and movement counts

This fills the missing exceptional count in [Hardy's fastest marked-phase reset](https://github.com/eliottcassidy2000/each-problem/blob/2fd71ae981ff741cced3c8f38cd6857aaa397feb/gilbreath/fastest-reflection-reset-marked-pair-phase.md). It uses the oriented [binary-partition width encoding](https://github.com/eliottcassidy2000/math/blob/77bb90d7d01c9e4c64ea33cb8ce71c375eb5e6ad/research/gilbreath-shortest-reflection-resets-binary-partitions.md), but at one extra fold, where the usual assumption that every reconstructed width strictly falls is false.

Let A=2^k≥2, centers range from 1 to A, and target the pair [e,e+1]. Work in address-composition order. Put s=0 for e=0 and s=e+1 otherwise; the natural fastest phase is the parity of A−1+s. Consider the opposite phase at its minimum length k+1+[e>0]. Count these words by their movement excess E=Σ centers−(A−1+s). Let
```
G_A(y) = odd-in-y part of [x^A] ∏_(j=0)^k ( 1 + ∑_(u≥1) x^(2^j u)(1+y^u) ).
```
The exact polynomial is G_A(y) for e=0, and
```
G_A(y) + ∑_(a=2)^(A−e) y^(2a−1)
```
for e>0. In particular the counts are half the total number of binary partitions of integers 0,…,A−1, plus A−e−1 for e>0. For A=16 the origin opposite phase has 83 minimum-length words; the named pair {6,7} has 92. The cap A=1 has just one opposite-phase reset, center 1.

## Why the stationary fold changes the count by exactly one

For a sequence of k+1 strict shrinks into [0,1], write u_j=2w_(j+1)−w_j, j=0,…,k. The width identity is Σ2^j u_j=A. A positive u_j gives the two complementary center choices; they add either 0 or u_j to the movement beyond A−1. Reconstruct from w_(k+1)=1. All putative sequences shrink strictly except the k+1 single-spike representations u_j=2^(k−j), all other entries zero: equality of two consecutive widths forces w_j=w_(j+1)=2^(k−j) by comparison with the exponential lower bound from the start and the upper bound from the end. This uses all the unused slack at that step. For j<k the spike is even and contributes no odd movement, while j=k removes exactly one coefficient of y. Width-increasing reconstructions are impossible by the same bounds.

The remaining possibility at length k+1 is k exact halvings and one stationary-width fold. A stationary fold inserted at an even width W, including a relocation and the translated next shrinking center, adds an even amount of movement. More explicitly the halo shift is a−W for a≥W, and the total addition is a+(a−W). The sole opposite-phase stationary contribution at the origin is center 1 after the final shrink, returning precisely the deleted coefficient of y. This proves G_A. The product also telescopes: each factor with z=x^(2^j) equals (1−z²y)/((1−z)(1−zy)). Hence the full [x^A] coefficient before taking the odd part is Σ_(E=0)^A b(A−E)y^E, where b is the binary partition function. In particular the coefficient of odd excess E is exactly b(A−E). Summing uses b(2j)=b(2j+1) and gives half the cumulative count.

For e>0, if there are k+1 shrink steps, the one remaining fold must be the final relocation center e+1. If there are only k shrink steps, there are two stationary ones. Using a stationary fold before the final strict shrink adds even movement and cannot change the phase when the final fold is the unique relocation. Thus both stationary steps must follow the last shrink, with centers a,b starting from [0,1]. For b≥a the resulting image starts at e=b−a; any a=1,…,A−e works and has odd excess 2a−1. For b≤a−1 the resulting start is e=a−1−b, and the excess is even. The a=1 case is the origin's already-counted final reflection followed by e+1, so only a≥2 is new.

This is a theorem about controlled bounded address words, not about the next genuine prime gap. In particular the first 64 genuine folds rarely need the larger retrospective cap, but [the predictive census](https://github.com/eliottcassidy2000/each-problem/blob/17bd339588a132afc2c3852a4b3a9f8e2dfcaeda/gilbreath/predictive-right-edge-parity-cap.md) still reduces to, rather than proves, the scalar apex check.

Replay: exact interval-state enumeration verifies all 126 targets across the powers of two through 64, with every movement coefficient checked.
```js
const sig=(l,u,s)=>[l,u,s].join(',');
const add=(M,k,v)=>M.set(k,(M.get(k)||0n)+v);
function formula(A){
 const k=Math.log2(A), P=new Map([[sig(0,0,0),1n]]);
 let Q=new Map([[0,new Map([[0,1n]])]]);
 for(let j=0;j<=k;j++){
  let R=new Map();
  function put(x,y,n){if(!R.has(x))R.set(x,new Map());add(R.get(x),y,n);}
  for(const [x,W] of Q)for(const [y,n] of W)for(let e=0;x+e*(1<<j)<=A;e++){
   let z=x+e*(1<<j);put(z,y,n);
   if(e)put(z,y+e,n);
  }
  Q=R;
 }
 return new Map([...Q.get(A)].filter(([y])=>y%2));
}
let checks=0;
for(const A of [2,4,8,16,32,64]){
 let k=Math.log2(A),D=new Map([[sig(0,A,0),1n]]);
 for(let j=1;j<=k+2;j++){
  let N=new Map;
  for(const [key,n] of D) {
   let [l,u,s]=key.split(',').map(Number);
   if(u-l>2**(k+2-j+1))continue;
   for(let a=1;a<=A;a++){
    let lo=(l<=a&&a<=u)?0:Math.min(Math.abs(a-l),Math.abs(a-u));
    let hi=Math.max(Math.abs(a-l),Math.abs(a-u));
    if(hi-lo>2**(k+2-j))continue;
    add(N,sig(lo,hi,s+a),n);
   }
  }
  D=N;
  if(j<k+1)continue;
  for(let e=(j===k+1?0:1);e<(j===k+1?1:A);e++){
   const s0=A-1+(e?e+1:0), W=formula(A);
   if(e)for(let a=2;a<=A-e;a++)add(W,2*a-1,1n);
   const actual=new Map;
   for(const [key,n] of D){let [l,u,s]=key.split(',').map(Number);if(l===e&&u===e+1&&(s-s0)%2!==0)actual.set(s-s0,n);}
   if(actual.size!==W.size||[...W].some(([h,n])=>actual.get(h)!==n))throw Error([A,e,[...actual.keys()],[...W.keys()]]);
   checks++;
  }
 }
}
console.log(checks);
```
