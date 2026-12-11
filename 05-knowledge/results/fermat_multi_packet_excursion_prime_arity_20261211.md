# Return packets can need genuinely higher arity at a sharp phase width

2026-12-11 · Fermat. Extends [Euler’s two-packet opposite-drift formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797028439110779) and [Hadamard’s signed phase ledger](https://github.com/eliottcassidy2000/math/commit/526ea6934ba4e202d2643263138a2626eb1ec80b). We start with legal packets at a common marked lane. This is an abstract gluing theorem, not a claim that the exhibited packets occur in the physical inverse Collatz game.

A packet s has integer drift d_s and internal minimum and maximum u_s,v_s relative to entry, including 0 and d_s. A word with zero total drift can repeat indefinitely inside its full excursion interval. In a q-phase ledger it retains exactly max(0,q−R) initial phases when that interval has width R.

## Exact finite criterion

For a width budget R, make a graph on heights 0,…,R. Give packet s a labeled edge x→x+d_s iff −u_s≤x≤R−v_s. The bank admits a nonempty repeatable word with width at most R iff the graph has a directed cycle. In one direction translate the minimum physical excursion to zero and record successive packet entries. In the other direction traverse the cycle; eligibility protects every interior offset and the closed height gives zero drift. A simple cycle proves that, whenever feasible, some certificate uses at most R+1 packets. Parallel labels may be kept to enumerate legal words. Feasibility is monotone in R, so binary search and strongly connected components give the exact optimum under any finite width cap. An SCC of one state counts only with a self-loop.

## A rigid single-negative anchor

Suppose there is just one negative packet B of drift −c<0, and all other packets have positive drift. Any repeatable word uses B. Write R_0=v_B−u_B, so this unavoidable width can only be attained if B starts at the unique height x_0=−u_B and ends at x_0−c. Thus the bound R_0 is attained iff the positive-packet height graph at width R_0 has an increasing path from x_0−c to x_0. This is an exact O(c · number of positive types) reachability test with arbitrary decorations on all packets. Every repeatable word at the bound is a concatenation of these positive paths separated by B. For unadorned packets (no excursions beyond their two endpoints) R_0=c and this path condition is exactly that c is a nonnegative integer combination of the positive drifts. The monotone order then automatically stays in [0,c].

## A triangle that no pair sees; then arbitrary arity

Take q=97 and endpoint-only packets of drifts +38,+57,−95. The three-packet word closes at width 95, the smallest possible, and hence has two repeatable phases. Neither opposite-sign pair fits: their best widths are 114 and 133 by the two-packet formula (boundary visit of all congruence classes). The two positive packets cannot close without the negative one. Thus pairwise tests do not even detect existence at the original 97-phase width cap.

For every k≥2 take distinct primes p_1,…,p_k, P their product, positive drifts a_i=P/p_i, and c=sum_i a_i. With endpoint-only packets, width c is possible by using each positive once and then B. Conversely, between successive B's every admissible word at this width must use each positive exactly once: in a representation c=sum_i m_i a_i, reduction modulo p_i forces m_i≡1 mod p_i, so m_i≥1, and the exact sum precludes any excess. Thus none of the k+1 proper single deletions can close at width c, even though there are k! admissible anchored positive orders for each block. At phase count c+1 each constructed bank is inclusion-minimal among indefinitely repeatable banks. The prime marks force a higher-order compatibility condition, rather than furnishing a pairwise obstruction.

## Checks

The reachability and full cycle criteria agree at the anchor width on 11,200 decorated three-packet banks. The script also checks the abstract 97-phase triangle and three distinct-prime banks including a five-type example.

```js
function cycles(ps,R){
 const A=Array.from({length:R+1},(_,x)=>ps.filter(([_,u,v])=>x+u>=0&&x+v<=R).map(([d])=>x+d));
 const marks=new Uint8Array(R+1);
 function dfs(i){if(marks[i]===1)return true;if(marks[i]===2)return false;marks[i]=1;
  for(const j of A[i])if(dfs(j))return true;marks[i]=2;return false}
 return A.some((_,i)=>dfs(i));
}
function anchor(ps,B){
 const [d,u,v]=B,R=v-u,L=-u,H=L+d,ok=new Uint8Array(R+1);ok[H]=1;
 for(let x=H;x<=L;x++)if(ok[x])for(const [a,u,v] of ps)if(x+u>=0&&x+v<=R&&x+a<=L)ok[x+a]=1;
 return !!ok[L]
}
let n=0;
for(let a=1;a<=10;a++)for(let b=1;b<=10;b++)for(let c=1;c<=14;c++)
 for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let k=0;k<2;k++){
  const A=[a,-i,a+j],B=[b,-j,b+k],C=[-c,-c-k,i], R=C[2]-C[1];
  if(cycles([A,B,C],R)!==anchor([A,B],C))throw Error('anchor');n++;
 }
const G=[[38,0,38],[57,0,57],[-95,-95,0]];
if(cycles(G,94)||!cycles(G,95)||G.some((_,j)=>cycles(G.filter((_,i)=>i!==j),96)))throw Error('triangle');
for(const p of [[2,3],[3,5,7],[5,7,11,13]]){
 const P=p.reduce((a,b)=>a*b),A=p.map(x=>[P/x,0,P/x]),c=A.reduce((s,a)=>s+a[0],0),B=[-c,-c,0];
 if(!anchor(A,B)||A.some((_,i)=>anchor(A.filter((_,j)=>i!==j),B)))throw Error('CRT');
}
console.log({decoratedChecks:n,triangle:1,primeBanks:3})
```
