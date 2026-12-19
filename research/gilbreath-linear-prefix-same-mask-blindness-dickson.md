# Arbitrary finite prime-probe blindness with a common hot mask and linear width

Assume Dickson's prime-tuple conjecture as in [the arbitrary-horizon construction](https://github.com/eliottcassidy2000/math/blob/2a082dceb21b309315b59099d58f6f5910f60d52/research/riemann-gilbreath-arbitrary-horizon-untouched-prime-probe-blindness-dickson.md). For each r>=1 and modulus m>=2 there are arbitrarily late unedited prime-window pairs sharing r consecutive real successor half-gaps. Their local fronts differ at exactly one cell at all r+1 stages, with the same full mod-m row, hot mask, and maximum. All prime-valued hypothetical first-cooling probes again miss the difference at every stage. Their initial fronts can have length **8r+9**, instead of using a periodic prefix of length r times a power of two. The apex is the differing site; equality of the apex or histogram is not claimed.

## Two preserved hot endpoints

Start with a common prefix in {0,H}, followed by a final a or b, where H=4m, a=2 and b=m+2. Use common appended half-gap H. The common prefix grows by one, again in {0,H}; the input to the last fold is either 0 or H. Thus the output last pair is (a,b) or (H−a,H−b), or the reverse situation in later stages. All four heights lie in [2,H−2], the difference stays nonzero and divisible by m, and the hot mask and maximum (if the prefix has an H) agree. Nothing further to the right has to merge. This is why a **terminal** mark avoids the loss for interior aliases that require immediate reunification.

## A linear protective prefix

Set L=8r+8. In the initial prefix fix the even positions to H and let the odd positions be independent fair values 0 or H. Normalize by H. Write T for one common binary append, starting its nested folds at 1. At output position j+1, the coefficient of old input j is 1 and no coordinate beyond j occurs. Indeed y_(j+1)=y_j+x_j modulo 2. Inductively, after t steps the output at t+j contains initial coordinate j with coefficient 1 and can depend only on initial coordinates <=j. On the K=4r+4 output positions with t+j and j odd, the affine map on the K free input bits is triangular and invertible. At each fixed t these positions are therefore independently fair, although different t are not independent.

If X is their number of ones, then
```
Pr(X<r) <= 2^r (3/4)^K = (81/256)(81/128)^r.
```
This follows by applying Markov to 2^(-X). Multiplying by r+1 by the union bound gives less than one for every r>=1: the product (r+1)(81/128)^r decreases from r=1. Hence a prefix exists with at least r copies of H at all stages 0,...,r. Its first cell is H and no two zeros are adjacent initially. The neighboring-sum inverse from the prior construction thus gives genuine initial positive half-gap tapes for both full fronts.

For every future marked label seen from a stage, its half-gap is kH with 1<=k<=r. The first k−1 copies of H in the common prefix subtract H without cooling; the kth cools to zero. Thus no future marked label is a separating probe, a necessary condition before imposing compositeness guards. Making the two rails disjoint and using the [same admissible CRT/Dickson step](https://github.com/eliottcassidy2000/math/blob/2a082dceb21b309315b59099d58f6f5910f60d52/research/riemann-gilbreath-arbitrary-horizon-untouched-prime-probe-blindness-dickson.md) gives the result. Scale H,a,b and the gaps by a common multiple of the small primes of the tuple before listing separating probes; the structural assertions survive this scaling. This is conditional prime existence and does not address the anchored prime-2 wall.

The geometric distinction is the one between an interior seam with a midpoint merge and a terminal seam with no outgoing compatibility test. The prefix needs enough marked hot sites at each time, not a rigid periodic spacing between them.

## Finite replay of the linear-width construction

```js
let seed=74137;
const randomBit=()=>{seed=(1664525*seed+1013904223)>>>0;return seed>>>31;};
function push(x,h){const y=[h];for(const z of x)y.push(h=Math.abs(h-z));return y}
function first(x,h){for(let i=0;i<x.length;i++){h=Math.abs(h-x[i]);if(x[i]>=2&&h<=1)return i}return -1}
for(let r=1;r<=40;r++){
 let prefix;
 for(let tries=0;tries<1000;tries++){
  const p=Array.from({length:8*r+8},(_,j)=>j%2?randomBit():1);
  let q=p,ok=true;for(let t=0;t<=r;t++){if(q.reduce((a,b)=>a+b,0)<r){ok=false;break}q=push(q,1)}
  if(ok){prefix=p;break;}
 }
 if(!prefix)throw Error('prefix');
 for(const m of [2,3,5,8]){
  const H=4*m,p=prefix.map(x=>x*H);
  let x=[...p,2],y=[...p,m+2];
  for(let t=0;t<=r;t++){
   if(x.some((a,i)=>i<x.length-1&&(a!==y[i]||a!==0&&a!==H)))throw Error('common prefix');
   const u=x.at(-1),v=y.at(-1);if(u===v||(u-v)%m||Math.min(u,v)<2||Math.max(u,v)>H-2)throw Error('tail');
   for(let j=1;j<=r;j++)if(first(x,j*H)!==first(y,j*H)||first(x,j*H)<0)throw Error('future prime');
   x=push(x,H);y=push(y,H);
  }
 }
}
```
