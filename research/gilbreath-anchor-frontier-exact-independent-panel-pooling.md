# Exact pooling law for the integer Gilbreath anchor frontier

Use the [valid uncontracted one-panel frontier](https://github.com/eliottcassidy2000/math/blob/7972f36f41625dc1d0eb48cd29c559badcb37381/research/gilbreath-uncontracted-integer-anchor-gap-frontier.md) as input. For B **independent copies of that budget problem**, use one shared allotment A of anchors. Minimize the total number of gap reads. Let H_B(A) be the real lower-hull value, with both coordinates of the one-panel hull multiplied by B. The exact integer value is ceil(H_B(A)), except as follows:

| Anchor count | Extra gap reads |
|---|---:|
| B+1 <= A <= 5B+1, with A-B odd | 2 |
| 5B+3 <= A <= 11B-1, with A-B odd | 1 |

Pooling does not remove the integer obstruction. There are exactly 5B exceptional anchor counts, even though the maximal extra cost stays two. The model pools budgets, not sources: it does not identify or splice any actual prime windows.

## Proof

Write F(a) for the one-panel integer value at budget a. The pooled minimum is the B-fold min-convolution; total anchor slack may be allocated to any copy because F is nonincreasing. The rounded pooled hull is a lower bound everywhere by convexity.

On any face with integral slope and no one-panel correction, every integer count is attainable on the face, so copies attain the pooled line. On any later face of half-integer slope with no one-panel correction, every even offset from its left endpoint is available on the face. Its length is even for each such face; an odd total offset is attainable with just one odd local offset, paying exactly the single rounding loss. These facts from the one-panel table handle the first face [0,B] and the faces at A>=11B.

On the face [B,5B], the doubled excess relative to its supporting line is 2F(a)+7a-371. It is nonnegative at every a, zero at a=1,3,5, and at least 5 at every even a. An even A-B can be made entirely from 1,3,5. For odd A-B at least one copy must use even a, so the total doubled excess is at least 5 (two more gaps than rounding, which costs one half). Equality is possible by placing one copy at a=2 or 4, both of doubled excess 5, with the rest at 1,3,5.

On [5B,11B], the supporting-line excess is F(a)+3a-183. Its zero set is {5,7,9,11}; its one set is {3,8,10,12,13}. These lists are read off the exact one-panel formula, or obtained by substituting into its affine pieces. Even A-B is attainable with zero excess. At odd A-B at least one even a is needed, so excess is at least 1. An excess-one plan must have exactly one even choice from {8,10,12} with the rest in the zero set; it cannot reach A=5B+1 because its least possible anchor total is 5B+3. There A=5B+1 is realized with excess two by taking one 6 and all other copies at 5. Every remaining odd A through 11B-1 uses one 8 or 10 and zero-excess choices elsewhere. This proves all faces, including their seams. The total count is (2B+1)+(3B-1)=5B.

## Integer replay

The direct min-convolution checks every anchor budget for one through eight copies, independently of the case split.
```js
const H=[[0,222],[1,182],[5,168],[11,150],[17,135],[25,119],[41,95],[112,24],[160,0]];
const fix={2:2,4:2,6:2,8:1,10:1};
function val(N,a){const j=H.findIndex(([x])=>x*N>=a);
 if(!j)return 222*N;
 const [x,y]=H[j-1],[z,w]=H[j];return Math.ceil((y*(N*z-a)+w*(a-N*x))/(z-x));
}
const F=Array.from({length:161},(_,a)=>val(1,a)+(fix[a]??0));
let A=[0];for(let n=1;n<=8;n++){
 let B=Array(160*n+1).fill(Infinity);
 for(let a=0;a<A.length;a++)for(let b=0;b<=160;b++)B[a+b]=Math.min(B[a+b],A[a]+F[b]);
 A=B;
 for(let a=0;a<A.length;a++){
 const odd=(a-n)&1;
 const extra=odd&&a>=n+1&&a<=11*n-1 ? (a<=5*n+1?2:1) : 0;
 if(A[a]!==val(n,a)+extra)throw [n,a,A[a],val(n,a),extra];
}
console.log(n,A.length);
}
```
