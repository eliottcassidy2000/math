# Uniform Rule 126 sparsity along subcharacteristic curves, with no rationality assumption

Let $u(t,x)$ denote elementary Rule 126 started from one live cell at the origin. Let a real function $f$ on nonnegative time have Lipschitz constant at most $1-\delta$, with $0<\delta\le1$, and let $x_t=\lfloor |f(t)|\rfloor$. The negative of this sampled spatial coordinate is equivalent by reflection. Choose any integer $r$ with $2^r>8/\delta$, and set
$$
\eta= -\frac{\log_2(1-2^{-r})}{r}>0 .
$$
There are $O_\delta(T^{1-\eta})$ live samples through time $T$, uniformly over these functions and their intercepts. Every sufficiently late reset time $2^k-1$ is live, so the sample has density zero and is not eventually periodic. In particular, this covers all real slopes of absolute value less than one, as well as variable-speed paths that can reverse direction arbitrarily. No finite carry automaton or approximation of the slope is needed.

**Two incompatible blocks.** Use the exact [domino–Pascal predicate](https://github.com/eliottcassidy2000/math/blob/ba6b95b85e0b8b866fe255c1b17bfac4c9fc85f3/research/rule126-rational-rays-carry-automaton-zero-density.md). In the dyadic time block $L\le t<2L$, put $C=2L-1$ and $d=C-t$. A live site in the right cone satisfies $x_t=d+2j+\epsilon$, where $j\ge0$, $\epsilon\in\{0,1\}$, and the bitwise AND $d\mathbin{\&}j=0$. Sites outside the cone cannot be live. Define
$$
J$d$=\bigl(|f(C-d)|-d\bigr)/2.
$$
At a hit, $J$d$=j+e$ for $0\le e<1$; for $a<b$, (J(a)-J(b)$ lies between $\delta(b-a)/2$ and $(1-\delta/2)(b-a)$.

Consider any aligned dyadic block $[D,D+N)$ of offsets in $[0,L)$ with $N\ge2^r$. Set $H=D+N/2, E=D+N, h=N/2^r$. On the final $h$ offsets before $E$, all bits of $d\bmod N$ above the lowest $\log_2 h$ bits are 1. Consequently every hit there has $0\le j\bmod N<h$. The same reasoning before $H$ uses $N/2$ instead of $N$. A hit before $E$ therefore puts (J$E$) within the interval $[m-h,m+h)$ around some $m\in N\mathbb Z$: indeed $J$d$\in[m,m+h)$ and (0\le J$d$-J$E$\le h). A hit before $H$ puts (J$H$) within the same error interval around a multiple of $N/2$. If both hit, their difference would be at distance at most $2h$ from ($N/2$\mathbb Z). But the Lipschitz inequalities place (J$H$-J$E$) inside $[\delta N/4,(2-\delta)N/4]$, whose distance from that lattice is at least $\delta N/4>2h$. At least one of those two specified subblocks must be wholly dark. This uses the actual binary addresses, not just the counts of allowed offsets.

**Iteration.** Divide each surviving aligned block into its $2^r$ aligned children. At most $2^r-1$ can survive. A block with $L=2^k$ therefore has at most ($2^r-1$^{\lfloor k/r\rfloor}2^{k\bmod r}$ live samples. Sum over the dyadic time blocks. The center reset rows are full across the cone, and eventually $x_t\le t$ since (|f(t)|\le |f(0)|+$1-\delta$t). The speed margin matters: the strictly interior path $x_t=t-1$ at $t\ge1$ is always live, since it has $j=L-1-d$, the binary complement of $d$ on $k$ bits. Thus excluding contact with the edge without a speed margin is insufficient.

## What transfers, and what does not

Wolfram shows [special inputs on which Rule 126 behaves like Rule 90](https://wolframscience.com/nks/p269--special-initial-conditions/). Here the public one-cell input of Rule 126 is a separate exact control, and the gap comes from two incompatible dyadic lattice phases. A total occupancy count does not identify which of the two named children is excluded. This refines the [Gray-panel incidence law](https://github.com/eliottcassidy2000/abstract-structures/blob/603a717653fda3b7094240b412af54d52f682d7d/abstract-concepts/rule126-joint-live-columns-gray-incidence.md): an observer following a curve needs simultaneous addresses at its prescribed times, not merely spatial or temporal counts. Gilbreath retains a Pascal parity layer, but its integer absolute differences do not give the Rule 126 hit predicate. Neither this result nor the rational carry graph proves anything about eventual periodicity of the [official Rule 30 prize column](https://rule30prize.org/).

## Independent finite replay

This directly evolves Rule 126 and checks 46,035 sampled cells on rays and on triangular-wave paths, including paths whose spatial sign changes. It also checks the two-child exclusion on 3,426 aligned dyadic blocks. The replay is a check of the argument, not the proof of its infinite scope.

```js
const block = (f,Q,k,r) => {
 const L=1<<k, s=2*L-1, live=[];
 for(let d=0;d<L;d++){
  const x=Math.floor(Math.abs(f(s-d))/Q),j=(x-d)>>1;
  live.push(x>=d && !(d&j));
 }
 let tests=0;
 for(let N=1<<r;N<=L;N*=2)for(let D=0;D<L;D+=N){
  const h=N>>r, H=D+(N>>1),E=D+N;
  if(live.slice(H-h,H).some(Boolean)&&live.slice(E-h,E).some(Boolean))
   throw Error([Q,k,r,D,N]);
  tests++;
 }
 return [live,tests];
};
const tri=(t,p)=>{let s=((t%p)+p)%p;return Math.min(s,p-s);};
const Q=32,spec=[];
for(let a=-28;a<=28;a+=4) {
 const r=Math.floor(Math.log2(8/(1-Math.abs(a)/Q)))+1;
 spec.push([[t=>a*t,t=>a*tri(t,103),t=>a*(t-2*tri(t,67))],r]);
}
let checks=0,tiles=0;
const B=1n<<1050n, cap=(B<<1051n)-1n,F=z=>(((z<<1n)|z|(z>>1n))^((z<<1n)&z&(z>>1n)))&cap;
for(let [fs,r] of spec)for(let f of fs){
 let z=F(B);
 for(let k=0;k<=9;k++){
  const L=1<<k,[v,n]=block(f,Q,k,r);tiles+=n;
  for(let t=L;t<2*L;t++,z=F(z)){
   const x=Math.floor(Math.abs(f(t))/Q);
   if(Boolean(z&(B<<BigInt(x)))!==v[2*L-1-t])throw Error([t,x]);
   checks++;
  }
 }
}
console.log(checks,tiles);
```
