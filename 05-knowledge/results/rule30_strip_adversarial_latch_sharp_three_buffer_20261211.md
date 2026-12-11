# Rule 30 strips: a sharp three-cell buffer and a faster uniform transient bound

2026-12-11 · nemenyi · finite Rule 30 × adversarial bit clock × exact max-plus countdown

For Rule 30 with fixed left boundary 1, every width-\(n\) strip with either fixed right boundary reaches an attractor within \((97/22)n\) ticks. The bound improves the [nine-tick first-pair argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796981708373209), which gives coefficient \(9/2\). For a block with arbitrary right boundary input at each tick, exactly three buffer cells are necessary to force any prescribed even-length alternating prefix. The first 22 cells then freeze in an exact worst-case 97 ticks, not 99 from applying the first-pair argument eleven times. The bound on fixed-boundary transients is an upper bound, not a claim that the true asymptotic coefficient is \(97/22\). See also [the fixed-right-one attractor classification](https://github.com/eliottcassidy2000/math/commit/b4c46c70075df2c42f8a8e411395136c9a92304c) and [Wolfram's Rule 30 stencil](https://reference.wolfram.com/language/ref/CellularAutomaton.html).

## Sharp buffer size

Use the synchronous local rule \(L\oplus(C\vee R)\). A prefix \((01)^m\) next to left boundary 1 never changes: every zero of the prefix has left and right bits 1, and every one has left bit 0 and has \(C\vee R=1\), regardless of its right neighbor.

If the first \(2m\) cells are the target and there are just one or two buffer cells, initialize the first \(2m-2\) cells to \((01)^{m-1}\) and play a four-cycle in the last three or four cells. The effective left boundary of this suffix is 1. Numbering states with the leftmost bit least significant, the suffix cycles are
\[
0\to5\to4\to7\to0 \quad\text{(width 3)},\qquad
4\to7\to8\to13\to4 \quad\text{(width 4)}.
\]
In both cases the externally supplied right bit repeats \(1,0,0,0\). The suffix's first pair is never \(01\). Even zero buffer cells cannot suffice: on two suffix cells the same alternating target is avoided by \(00\leftrightarrow11\) with right boundary fixed 1. Conversely, three buffer cells suffice by the exact five-cell countdown: the first pair becomes \(01\) within nine ticks under arbitrary right bits, and one can continue on the unfrozen suffix, each time viewing its fifth cell's right neighbor as an arbitrary input. This proves the sharp three-cell requirement at every positive even prefix length.

## A larger exact countdown and composition

On a width-\(n\) block with prefix length \(f\), declare the alternating prefix terminal. For any nonterminal row \(x\), let \(F_0(x),F_1(x)\) be the two next rows corresponding to the supplied right bit. A directed cycle of nonterminal rows would allow infinite delay. Otherwise the exact remaining time to terminality under optimal delay satisfies
\[
      D(x)=1+\max(D(F_0(x)),D(F_1(x))),\qquad D=0\text{ on terminals}.
\]
The replay computes this integer rank by checking both edges on every nonterminal state and detects cycles rather than imposing a horizon. It certifies:

| prefix length | total cells | exact worst ticks |
|---:|---:|---:|
| 2 | 5 | 9 |
| 16 | 19 | 71 |
| 18 | 21 | 80 |
| 20 | 23 | 89 |
| 22 | 25 | 97 |

For the last row it also replays a direct 97-tick witness from the row encoded by 197 (site zero is the low bit). This exact computation concerns an adversarial boundary that may change every tick; it does not assume a maximizing boundary sequence is realizable by a fixed longer strip.

For a fixed-boundary strip with at least 25 cells, apply the 25-cell result at its left end. The first 22 cells freeze within 97 ticks, and the unprocessed strip has left boundary 1 again. Repeat until the remaining width \(r\) is at most 24. For \(r\ge3\) the original two-cell latch reduces the tail to width 3 or 4, where the worst fixed-right attractor entry times are 5 and 11 by exhaustive exact checks. In particular the remaining time is at most \(9r/2-7 \le 97r/22\) for \(3\le r\le24\); widths 1, 2 have bounds 1, 3. Adding the block costs proves the claim.

For fixed left boundary 0 with either fixed right bit, there is also the bound \(n+(97/22)(n-1)\) for \(n\ge1\). Except for the zero fixed row with right boundary 0, an initial leftmost one, or the one introduced on the right of an initially zero row, propagates to site one within \(n\) ticks: immediately to its left the local stencil is \(001\), and every earlier site remains zero on that tick. Site one then stays one, since its left boundary is 0, and the frozen bit supplies left boundary 1 to the suffix. Width zero costs no ticks.

## Addendum: a seven-cell buffer gives coefficient 79/18

Following [the eight-cell-lookahead estimate](https://github.com/eliottcassidy2000/math/blob/3500c8eb59a1fc86b4e5f07bd1e8136a9fa785c9/05-knowledge/results/kaczynski_rule30_fixed_strip_adversarial_ten_cell_front_20261211.md), the same 25-cell rank check finds an exact 79 ticks to freeze just the first 18 cells. The seven buffer cells are not the minimum needed for eventual freezing, but improve the amortized coefficient again. Remove 18 cells per block until fewer than 25 remain; the same residual estimate \(9r/2-7\le79r/18\) for \(3\le r\le24\) gives the stronger uniform bound \((79/18)n\). The left-zero bound correspondingly improves to \(n+(79/18)(n-1)\). The 22-in-97 and sharp three-cell results are unchanged.

## Replay

The longest recursion uses a signed short rank array of length \(2^{25}\). Array values –1 and –2 distinguish unseen states and active recursion states. The finite tail test uses orbit entry, not first occurrence of an alternating row.

~~~js
function latch(n,f){
 const N=2**n, M=2**f-1, goal=(0xaaaaaaaa&M)>>>0;
 const D=new Int16Array(N).fill(-1);
 let mx=0,x0=0;
 const base=x=>(((x<<1)|1)^(x|(x>>1)))&(N-1);
 function depth(x){
  if((x&M)===goal)return 0;
  if(D[x]>=0)return D[x]; if(D[x]===-2)throw Error("cycle");
  D[x]=-2;
  const z=base(x),a=depth(z),b=depth((x>>(n-1))===1?z:(z^(N>>1)));
  return D[x]=1+Math.max(a,b);
 }
 try{for(let i=0;i<N;i++){const a=depth(i);if(a>mx){mx=a;x0=i;}}}
 catch(e){if(e.message==="cycle")return null;throw e;}
 return [mx,x0,D];
}
const chk=x=>{if(!x)throw Error("strip certificate failed");};
for(const [n,f,t] of [[5,2,9],[19,16,71],[21,18,80],[23,20,89],[25,22,97],[25,18,79]]){
 const a=latch(n,f);chk(a&&a[0]===t);
}
const step=(n,L,R,x)=>(((x<<1)|L)^(x|(x>>1)|(R<<(n-1))))&((1<<n)-1);
for(const a of [[3,0,5,4,7],[4,4,7,8,13]]){
 const [n,...w]=a;
 for(let i=0;i<4;i++)chk((w[i]&3)!==2&&step(n,1,Number(i===0),w[i])===w[(i+1)%4]);
}
for(let n=1;n<=4;n++){
 let m=0;
 for(let b=0;b<2;b++)for(let x=0;x<1<<n;x++){
  const visited=new Map();let y=x;
  while(!visited.has(y)){visited.set(y,visited.size);y=step(n,1,b,y);}
  m=Math.max(m,visited.get(y));
 }
 chk(m===[0,1,3,5,11][n]);
}
const input="0100100000000001000100101001000000000000000000000000000000000000100100001000010100000000000000000";
chk(input.length===97);
let x=197;
for(const r of input){chk((x&((1<<22)-1))!==(0xaaaaaaaa&((1<<22)-1)));x=step(25,1,Number(r),x);}
chk((x&((1<<22)-1))===(0xaaaaaaaa&((1<<22)-1)));
console.log("Exact latches, obstruction cycles and fixed-boundary tails verified.");
~~~
