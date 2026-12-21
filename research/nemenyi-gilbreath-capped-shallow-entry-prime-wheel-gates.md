# Fixed shallow cap versus fixed wheel in Gilbreath mass-collapse examples

The [binary right-edge collapse](https://github.com/eliottcassidy2000/math/blob/80508253cee327f61f9c111b6a0c1fb29283cced/research/riemann-gilbreath-binary-tail-dyadic-mass-collapse.md) can survive an arbitrarily large fixed wheel if the cap is allowed to depend on that wheel, as in [Hardy's construction](https://github.com/eliottcassidy2000/math/blob/e9e7e4ed001953a0630f82a52d372139c9cbe3c1/research/hardy-gilbreath-wheel-admissible-dyadic-mass-collapse.md). Here is the converse quantifier and a small sharp gate at entry depth one.

Let h_i=(p_(i+1)−p_i)/2 be the positive half-gaps. Ask for a block with h_i<=B and first difference row already binary, equivalently |h_(i+1)−h_i|<=1. Require each marked vertex to survive a squarefree odd wheel Q; this does not require wheel adjacency. The exact longest path lengths in half-gaps are:

| Wheel primes | B=2 | B=3 | B=4 | B=5 |
|---|---:|---:|---:|---:|
| 3,5 | 5 | 7 | — | — |
| 3,5,7 | 5 | 6 | 35 | 35 |
| 3,5,7,11 | 5 | 6 | 22 | 33 |
| 3,5,7,11,13 | 5 | 6 | 22 | 31 |

Dashes do not assert a finite upper bound. The easiest two are actual-prime sharp **for every block starting above 7**: cap two has longest length five, attained at (7,11,13,17,19,23) or at its translated consecutive-prime witness (97,101,103,107,109,113). Cap three has longest length six, attained at (31,37,41,43,47,53,59). Thus a long mass-collapse countermodel at cap two or three cannot keep binary entry at depth one on actual primes. At caps four and five, an exact scan from 11 through 16,290,089 finds longest length 11 for both, attained from 55,787 through 55,849. The 22 and 31 wheel bounds are not claimed sharp for actual consecutive primes.

The finite state is the last vertex modulo Q and the last half-gap. From (r,h) the allowed moves are (r+2g,g) mod Q with g in [1,B], |h−g|<=1, and gcd(r+2g,Q)=1. Use every possible first edge. The listed base graphs have no reachable cycles. The extension through 13 can reuse the finite 1155 graph: a word survives the extra prime exactly when its cumulative offsets omit a residue mod 13, by CRT. This is a separate relative-offset filter, not an independent-gap model.

The mod-3 part can be read without a graph. At cap three, all non-3 gaps must alternate 1 and 2, because 1 and 2 change the prime's residue in opposite directions. A run of 3s cannot sit between two 2s (those would be consecutive non-3 steps of the same kind), and cannot touch 1 in a binary-entry block. Thus 3s are possible only at the two ends. The wheel then limits the remaining alternating core and terminal lengths.

**General quantifier.** For any fixed B choose Q containing every odd prime through 2B+1. In the index coordinate p=2j+1 mod Q, j=1,...,B is a full forbidden interval: each 2j+1 has a factor in Q. A jump of at most B cannot cross the B missing sites. Such gaps must therefore stay within one period's complementary interval. So a sufficiently large wheel defeats arbitrary-length capped blocks even without the first-row condition, but its needed size depends on B. This general gate says nothing about a binary entry that moves to deeper rows as the raw prime-gap cap grows.

## Replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function longest(Q,B){
 const seen=new Set(), memo=new Map();
 function go(r,g){
  const k=r*B+g;
  if(memo.has(k))return memo.get(k);
  if(seen.has(k))throw Error("cycle");
  seen.add(k);let out=0;
  for(let h=Math.max(1,g-1);h<=Math.min(B,g+1);h++){
   const t=(r+2*h)%Q;
   if(gcd(t,Q)===1)out=Math.max(out,1+go(t,h));
  }
  seen.delete(k);memo.set(k,out);return out;
 }
 let n=0;
 for(let r=0;r<Q;r++)if(gcd(r,Q)===1)
  for(let g=1;g<=B;g++)if(gcd((r+2*g)%Q,Q)===1)
   n=Math.max(n,1+go((r+2*g)%Q,g));
 return n;
}
const cases=[[15,2,5],[15,3,7],[105,3,6],[105,4,35],[105,5,35],
             [1155,4,22],[1155,5,33]];
for(const [Q,B,n] of cases)if(longest(Q,B)!==n)throw Error("height");
function admissible13(B){
 const Q=1155;let best=0;
 function dfs(r,g,s,n,seen13){
  if(seen13===8191)return;
  best=Math.max(best,n);
  for(let h=Math.max(1,g-1);h<=Math.min(B,g+1);h++){
   const u=s+2*h,t=(r+2*h)%Q;
   if(gcd(t,Q)===1)dfs(t,h,u,n+1,seen13|(1<<(u%13)));
  }
 }
 for(let r=0;r<Q;r++)if(gcd(r,Q)===1)
  for(let g=1;g<=B;g++)if(gcd((r+2*g)%Q,Q)===1)
   dfs((r+2*g)%Q,g,2*g,1,1|(1<<(2*g%13)));
 return best;
}
if(admissible13(4)!==22||admissible13(5)!==31)throw Error("13 refinement");
const max=16290089, mark=new Uint8Array(max+1);
for(let p=2;p*p<=max;p++)if(!mark[p])
 for(let q=p*p;q<=max;q+=p)mark[q]=1;
let prev=0,last=0;
const leaders=[2,3,4,5].map(B=>({B,n:0,best:0}));
for(let p=11;p<=max;p+=2)if(!mark[p]){
 if(prev){
  const g=(p-prev)/2;
  for(const x of leaders){
   if(g>x.B)x.n=0;
   else if(!x.n||Math.abs(g-last)>1){x.n=1;x.start=prev;}
   else x.n++;
   if(x.n>x.best){x.best=x.n;x.first=x.start;x.last=p;}
  }
  last=g;
 }
 prev=p;
}
if(leaders.map(x=>x.best).join()!=="5,6,11,11")throw Error("prime scan");
```
