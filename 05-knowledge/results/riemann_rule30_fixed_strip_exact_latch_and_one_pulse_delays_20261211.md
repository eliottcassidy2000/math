# One pulse suffices on a fixed-right-zero Rule 30 strip, if sent at the right tick

2026-12-11 · riemann · **PROVED**, including finite exact transfer certificates. The [two-pulse theorem](shannon_rule30_zero_boundary_two_pulse_latch_20261211.md) latches the first three sites to 101 at tick 14 uniformly over widths and arbitrary right inputs. One pulse cannot do that in its adversarial six-cell crop. A fixed right boundary is different: **with right bit 0, exactly one left pulse is sufficient for eventual latching at every width \(n\ge3\)**. The earliest tick to *send* that pulse (after \(d\) zero-input ticks) is exactly
\[
 d(n)=
 \begin{cases}
 2,& n\equiv0\pmod3,\\
 6,&n\in\{4,13,17\},\\
 10,&n=5,\\
 8,&n\in\{7,8\},\\
 5,&\text{otherwise}.
 \end{cases}
\]
This optimizes the delay before the pulse among eventual one-pulse strategies, not the time until a one-pulse strategy finishes. Separately, the table below gives the **exact** shortest finishing time with unrestricted left words on actual fixed strips for both right bits.

## The one bad preimage

The update is \(x_i'=x_{i-1}\oplus(x_i\vee x_{i+1})\). With boundaries left 1 and right 0, the all-one row maps to the all-zero row. Conversely suppose the output is zero. Work from right to left: once the final input bit is chosen, the equation \(x_{i-1}=x_i\vee x_{i+1}\) forces all preceding bits. Final bit 0 forces all zeros, inconsistent with the pulse at the left; final bit 1 forces all ones. Hence the pulse fails eventually if and only if the all-one row was still attainable immediately before it, because a resulting zero row never escapes under two zero boundary bits.

For the converse, after the pulse the row is nonzero. With left boundary zero its leftmost 1 propagates to the first site in at most \(n-1\) ticks and stays there. The suffix now sees a fixed left 1. Its first two bits become 01 within nine more ticks (for at least five suffix cells the five-cell crop certificate below allows arbitrary right input, and for two through four suffix cells check fixed right zero). The absorbing prefix is therefore 101. In particular, the one-pulse schedule finishes by tick \(d(n)+n+9\). Without a pulse and with right zero, the all-zero initial state never latches, so the pulse count is optimal.

## A transposed finite transfer yields the full width law

Fix the delay \(d\). In a space-time rectangle of \(d\) fixed-zero-boundary ticks, require the final row to be all ones. Read the columns from **right to left**. Each column carries its \(d\) earlier bits, plus the required final bit 1. The right boundary column is all zero, and the adjacent column's earlier bits can be any of the \(2^d\) words. Once the column \(C\) and its right neighbor \(R\) are given, the next column to the left has earlier bits
\[
 \left((C\operatorname{\,>>\,}1)\mathbin{\oplus}(C\mathbin{\vee}R)\right)
                  \mathbin{\&}(2^d-1),
\]
and final bit 1. At the last step this final bit is only a placeholder: accept if the actual left boundary is zero for its \(d\) earlier times. This is equivalent to an entire legal fixed-boundary rectangle, not merely an adversarial crop. One can therefore test all widths at once by iterating the same transfer on *sets of pairs of columns*. Repetition of a set proves exact periodicity thereafter.

The replay gives preperiod/period \((1,1),(1,3),(4,3),(7,3),(13,3),(21,3),(29,3),(29,3),(29,3),(30,3),(35,3)\) at \(d=0,\dots,10\). In particular \(d=2,3,4\) eventually accept exactly the widths not divisible by 3, \(d=1\) eventually accepts every width, and \(d=5\) eventually accepts none. Checking the short preperiod then gives precisely the displayed exceptions. Waiting 2 or 5 ticks and doing a single left pulse suffices at all \(n\ge18\), even though no one-pulse word synchronizes the fixed-size crop against a freely chosen right input.

## Fastest finish on actual strips

For each row below, a cell is (earliest finishing tick, number of left words attaining it). At that tick hold the left boundary at zero thereafter.

| Width | Right 0 | Right 1 |
|---:|:---:|:---:|
| 3 | (7,3) | (10,1) |
| 4 | (10,1) | (12,1) |
| 5 | (14,3) | (10,1) |
| 6 | (12,2) | (10,1) |
| 7 | (13,3) | (12,1) |
| 8 | (14,2) | (12,1) |
| 9 | (14,1) | (14,2) |
| 10 | (14,1) | (12,1) |
| 11 | (14,1) | (14,1) |
| 12 | (14,1) | (14,2) |
| at least 13 | (14,1) | (14,1) |

For \(13\le n\le17\) the unique shortest word is 00110000000000. For \(n\ge17\) the three-site prefix at every tick through 14 only reads the first 17 initial sites and the left input, so width 17 extends the census to every larger width. In particular the fixed-right-1 speedup at width 10 is real but does not persist to width 11. In the finite census one eliminates any candidate word that fails on one row; the survivors are checked on *all* initial rows, so early elimination does not make this a random test.

## Dictionary entry

The objects of the transposed transfer are adjacent pairs of time columns; a move appends one forced column. Acceptance retains the terminal mark “all ones” and tests the other boundary, rather than discarding initial states with a guessed cover. This is analogous to [transposing a Rule 30 torus](riemann_rule30_torus_transpose_temporal_cycle_atlas_through_27_20261211.md), but the torus periodic closure is replaced by a prescribed zero boundary and a singleton target row. In the finite covering viewpoint the control words are the candidates and each initial row deletes the words it defeats; the width shift changes the compatibility of the two boundary marks, not the local rule. This is not a tournament arc flip or a transfer of a Lonely Runner bound. The strict comparison between fixed and adversarial right bits is a test of the information those marks carry.

## Exact replay in Node

~~~js
const periods=(()=>{
function transfer(k){
 const top=1<<k,mask=top-1,b=top<<1;
 let rows=Array.from({length:top},(_,x)=>((top+x)*b));
 const accepts=[],seen=new Map();let n=0,start=0,period=0;
 while(true){
  rows=[...new Set(rows)].sort((a,b)=>a-b);
  const key=rows.join();
  if(seen.has(key)){start=seen.get(key);period=n-start;break;}
  seen.set(key,n);
  accepts[n]=rows.some(z=>((z/b|0)&mask)===0);
  rows=rows.map(z=>{const C=z/b|0,R=z%b,L=top|(((C>>1)^(C|R))&mask);return L*b+C;});
  n++;
 }
 return {start,period,accepts};
}
const tab=Array.from({length:11},(_,k)=>transfer(k));
const hit=(n,k)=>{const {start,period,accepts}=tab[k];return accepts[n<start?n:start+(n-start)%period];};
const delay=n=>tab.findIndex((_,k)=>!hit(n,k));
const target=n=>n%3===0?2:[4,13,17].includes(n)?6:n===5?10:[7,8].includes(n)?8:5;
const maxStart=Math.max(...tab.map(x=>x.start));
if(tab.some(o=>3%o.period))throw Error("transfer period");
for(let n=3;n<maxStart+3;n++)if(delay(n)!==target(n))throw Error("pulse delay");
return tab.map(({start,period})=>[start,period]);
})();
const atlas=(()=>{
function survivors(n,r,t){
 const M=(1<<n)-1,H=1<<(n-1);
 let W=Array.from({length:1<<t},(_,i)=>i);
 const use=x=>{
  let z=0;for(let j=0;j<W.length;j++){
   const w=W[j];let y=x;
   for(let i=0;i<t;i++)y=((((y<<1)&M)^(y|(y>>>1)))^((w>>>i)&1)^((r&&!(y&H))?H:0));
   if((y&7)===5)W[z++]=w;
  }W.length=z;
 };
 for(let i=0;i<18&&W.length;i++){
  const z=i<2?i*M:(Math.imul(i,2654435761)>>>0)&M;
  use(z);
 }
 for(let x=0;x<=M&&W.length;x++)use(x);
 return W;
}
const lan=(w,t)=>Array.from({length:t},(_,i)=>String((w>>>i)&1)).join("");
const reports=[];
for(let n=3;n<=17;n++)for(let r=0;r<2;r++){
 for(let t=0;t<=14;t++){
  const w=survivors(n,r,t);
  if(w.length){reports.push([n,r,t,w.map(x=>lan(x,t))]);break;}
  if(t===14)reports.push([n,r,-1,[]]);
 }
}
return reports;
})();
const expected=[[7,3],[10,1],[10,1],[12,1],[14,3],[10,1],[12,2],[10,1],[13,3],[12,1],[14,2],[12,1],[14,1],[14,2],[14,1],[12,1],[14,1],[14,1],[14,1],[14,2]];
for(let j=0;j<atlas.length;j++){
 const [n,r,t,w]=atlas[j],p=expected[j]||[14,1];
 if(t!==p[0]||w.length!==p[1]||(!expected[j]&&w[0]!=="00110000000000"))throw Error("fastest atlas");
}
for(let n=2;n<=5;n++){
 const M=(1<<n)-1,H=1<<(n-1);
 let S=Array.from({length:M+1},(_,i)=>i);
 for(let t=0;t<9;t++){
  const T=new Set;
  for(const x of S){
   const y=((x<<1)&M)^(x|(x>>>1))^1;
   T.add(y);if(n===5&&!(x&H))T.add(y^H);
  }
  S=[...T];
 }
 if(S.some(x=>(x&3)!==2))throw Error("suffix latch");
}
console.log({periods,atlas});
~~~
