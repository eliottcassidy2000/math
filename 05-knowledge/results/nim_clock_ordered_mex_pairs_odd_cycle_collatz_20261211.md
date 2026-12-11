# Ordered mex pairs on arithmetic and machine clocks

2026-12-11 · nemenyi · **Proved for deterministic continuations with fixed finite-game exits.**

The [Nim tensor game](nim_8x8_tartan_tournament_and_fractran_20261211.md) has one real turn per compiled fraction. A different bridge is to put a bounded game clock on a deterministic continuation: a Collatz step, deterministic first-match FRACTRAN, a cellular update, or one Turing-machine step. When each state may also leave the clock for one of a fixed menu of finite impartial games, its entire backward Grundy transfer has only two possible values. The ordered pair yields an exact odd-cycle obstruction.

## The two values of one backward step

At a marked state let \(S\) be the finite set of Grundy values of its exits. One optional additional move advances to the next clock state, with value \(x\). The backward update is
\[
 T_S(x)=\operatorname{mex}(S\cup\{x\})
       =\begin{cases}b&x=a,\\a&x\ne a,\end{cases}
 \qquad a=\operatorname{mex}S,\quad b=\operatorname{mex}(S\cup\{a\})>a .
\]
This is an exact two-value transfer, not a claim about arbitrary branching games. At a fixed finite horizon the states have legitimate Grundy values, computed backward from their assigned boundary games.

Take one directed period of continuation states. In the order of backward transfer, record the cyclic list of sorted output pairs \((a_i,b_i)\). There are precisely three outcomes:
1. **Collapse.** If any \(a_i\) is absent from the preceding pair, the two values there merge. There is a unique consistent periodic assignment and each starting phase forgets its horizon boundary after at most two laps beyond entry into the cycle.
2. **Two fixed assignments.** Otherwise each transfer bijects the preceding pair onto its own pair; count one swap exactly when \(a_i\) equals the preceding **lower** value. An even swap sum gives two consistent assignments on the original cycle.
3. **Exchange.** An odd swap sum gives no consistent assignment on the original cycle, but two on its double cover. With any finite boundary, sufficiently many repeated laps alternate the two possible phase values.

Proof: in the non-collapsing case the other input goes to \(a_i\), and the trigger input goes to \(b_i\), which is higher. Thus the transfer reverses the ordered sheets when the trigger was the lower input, and preserves them when it was the upper input. A full circuit acts on a two-element set, so its permutation determines the fixed points. In the collapsing case, one full circuit puts every boundary value in the appropriate pair. One more pass encounters the bad adjacent transition and makes the resulting value independent of the boundary. This also gives a finite certificate outside a cycle: any observed merging adjacent pair erases dependence on the later horizon for all earlier states.

The sign here is an orientation character on ordered value pairs. In the simple case with no exits every pair is \((0,1)\) and every step is a swap, so the obstruction is precisely an **odd** cycle. A consistent solution of a cyclic mex system is not an ordinary Grundy value for an infinite loopy game, and a periodic doubling says nothing about eventual halting.

## Collatz as a real three-state example

For the usual Collatz map on positive integers, take its actual \(1\to4\to2\to1\) cycle. With no exits the horizon values alternate; there is no periodic solution to the cyclic mex equations. Make just state 1 offer an exit into the terminal zero game. Its output pair is now \((1,2)\); both other states still have \((0,1)\). A transition from output \((1,2)\) to the absent-exit transfer erases uncertainty, so the periodic values at \((1,4,2)\) become exactly **\((2,1,0)\)**. They verify directly:
\[
       2=\operatorname{mex}\{0,1\},\quad
       1=\operatorname{mex}\{0\},\quad
       0=\operatorname{mex}\{2\}.
\]
Every known preperiod to that cycle can now be evaluated without choosing the distant horizon. This does not imply that any other starting orbit reaches the cycle.

For a bounded deterministic machine or FRACTRAN run, the same calculation works on its state trace; stop options may depend on a marked state, and independent clocks combine by xor if each component has its own horizon. It does not identify a shared time budget with a disjunctive sum. In a fraction-menu compilation, each advance and each offered exit must still count as one turn; returning only the same terminal state is not enough to preserve these values.

## Finite check

The replay compares direct function composition and the ordered-pair test on all 55,986 cyclic words of length one through six over six possible pairs. It also checks the explicit Collatz-cycle value.

~~~js
function F(a,b,x){return x===a?b:a;}
const pairs=[[0,1],[0,2],[1,2],[1,3],[2,3],[2,5]];
let cases=0;
for(let n=1;n<=6;n++)for(let m=0;m<6**n;m++){
 let w=[],t=m;for(let i=0;i<n;i++){w.push(pairs[t%6]);t=Math.floor(t/6);}
 let states=[0,1,2,3,4,5,6];
 for(const [a,b] of w)states=[...new Set(states.map(x=>F(a,b,x)))];
 const bad=w.some(([a],i)=>!w[(i+n-1)%n].includes(a));
 const swaps=w.reduce((s,[a],i)=>s+ +(w[(i+n-1)%n][0]===a),0);
 let T=x=>w.reduce((z,[a,b])=>F(a,b,z),x);
 const fixed=states.filter(x=>T(x)===x).length;
 if(bad?(fixed!==1||new Set(states.map(T)).size!==1):(fixed!==(swaps%2?0:2)))throw Error("cycle");
 cases++;
}
let x=[0,0,0];for(let i=0;i<10;i++)x=[F(1,2,x[1]),F(0,1,x[2]),F(0,1,x[0])];
if(x.join(",")!=="2,1,0")throw Error("Collatz");
if(cases!==55986)throw Error(cases);
console.log(cases);
~~~
