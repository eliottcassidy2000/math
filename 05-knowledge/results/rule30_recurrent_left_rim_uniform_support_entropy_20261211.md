# The recurrent Rule 30 left rim has fewer than 0.118 bits of support per column

[Gauss's first periodic fork at width 53,209](gauss_rule30_left_fringe_first_periodic_fork_53209_20261211.md) shows enormous collapse at finite widths. Here is a uniform all-width bound, independent of a census of deep forks. Let $R_w$ count the width-$w$ binary crops lying on cycles of the zero-left-boundary Rule 30 map
$$
 [T(x)]_i=x_{i-2}\oplus(x_{i-1}\vee x_i),\qquad x_i=0\text{ for }i<0.
$$
Then
$$
 R_w=O(\rho^w),\qquad \rho^{-8}+\rho^{-9}=1,\qquad
                  \log_2\rho=0.1177884431\ldots .
$$
Thus recurrent left crops carry at most $0.118w+O(1)$ bits of support, while the right-crop bijection preserves all $w$ bits. The bound concerns support after all transients at each finite width; it is not an estimate of transient duration or a sharp entropy constant.

## A branch consumes a temporal zero column

Represent a periodic crop by its columns in discrete time, extending them periodically. If a prior column $b$ is ever one, the next column $c$ is uniquely forced over its period: in the update $c'=a\oplus(b\vee c)$, a time with $b=1$ erases the old $c$. If $b\equiv0$, the two continuations satisfy $c'=a\oplus c$ and are complementary at the same time phase. They may be two phases of one wider cycle or different cycles, so count both. Only such zero columns can branch.

After the first nonzero column, consecutive identically zero columns are impossible, since their previous column would also be zero by the rule. Fix a zero column at spatial position $j$, with predecessor $a$ nonzero. Let $b$ at $j+1$ satisfy $b'=a\oplus b$, so $b$ is not identically zero. The column at $j+2$ is identically one: it updates by $c'=b\vee c$, and periodicity excludes a transient switch. Write $d,e,f,g,h$ for the columns at $j+3$ through $j+7$. Then
$$
 d'=1-b,\qquad e'=1-(d\vee e),\qquad
 f'=d\oplus(e\vee f),\qquad g'=e\oplus(f\vee g).
$$
In particular $d$ is not constant: a constant $b$ would give $a=0$.

## Short-gap ledger

A gap of length $r$ means that the next zero column occurs at $j+r$. Gaps below five do not occur: the first four columns after $j$ are nonzero, since $b$ is nonconstant, $c=1$, $d$ is nonconstant, and $e=0$ would require $d=1$ at every time.

* **Gap five.** A zero $f$ forces $d=e$. Equating their updates yields $b=d$, and then $b$ alternates, forcing $a\equiv1$. Both branches in that case give gap five. At this next zero column the predecessor alternates; the four-phase calculation below gives gap **21** for both of its own branches. So the two successive branch points have four joint continuations at total gap 26.
* **Gap six.** A zero $g$ forces $e=f$. Equating $e'=1-(d\vee e)$ and $f'=d\oplus e$ requires $d=e=1$ at every time, incompatible with $e'=0$. This gap is impossible.
* **Gap seven.** A zero $h$ forces $f=g$, and equating their updates gives $d=ef$ pointwise (ordinary bit product). The allowable $(d,e,f)$ states evolve in the cycle $000\to010\to001\to111\to000$. Thus $d$ has one pulse in four, $b$ has one zero in four, and $a=b'\oplus b$ is a period-four word with two neighboring ones. For this predecessor, the two branches have gaps **7 and 29**, respectively.
* **Gap eight.** A zero at $j+8$ forces $g=h$. Equating their updates gives $e=fg$, so the next time step requires $1-(d\vee fg)=(d\oplus f)(f\oplus g)$. The $(f,g)$ state $01$ is impossible, state $00$ forces $d=1$ and moves to $10$, state $10$ forces $d=0$ and moves to $11$, and state $11$ either moves to $10$ with $d=0$ or to $00$ with $d=1$. Therefore $d$ is all-zero, or has runs of ones exactly two long separated by odd-length zero runs. The two branches issuing from $j$ have complementary $b$, hence complementary $d$. Both cannot satisfy this condition. Thus among two branches with no gap-five or gap-seven case, at most one has gap eight and the other has gap at least nine.

The finite entries 21 and 29 use only a four-time-bit calculation. Given the previous two masks $A,B$, try each initial bit of $C$, run $C'_t=A_t\oplus(B_t\vee C_t)$ for four ticks and retain those that return to the initial bit. The alternating predecessor masks are 5 and 10; for each, the two gaps are $21,21$. The masks with two adjacent ones are 3, 6, 12 and 9; for each, the gaps are $7,29$. Between zero columns the extension is unique, so the four-phase calculation proves the full next-gap statement, not just a lower bound on one branch.

## Charge branches for the distance they consume

Count suffixes from a given recurrent prefix ending at a zero column. Inductively bound their number at remaining width $L$ by $C\rho^L$, for a fixed universal $C$ covering $L<29$. In the generic case, the two branch costs are at least 8 and 9 (or both at least 9); their weights sum to at most $\rho^{-8}+\rho^{-9}=1$. A branch cut short before its next zero gives just one suffix, also covered by the same estimate since $L\ge29$. In the gap-seven case the sum is $\rho^{-7}+\rho^{-29}<1$. In the gap-five case treat two branch points together, with total weight $4\rho^{-26}<1$. Both strict inequalities follow already from $\rho>2^{1/9}$. This proves the induction, including the cases where the available width ends amid a deterministic continuation.

Before the first one all columns are uniquely zero, and after that first one the continuation is unique until the first zero time column. Sum the suffix bound over positions of the first one, plus the all-zero crop, to get $O(\rho^w)$. The argument counts every recurrent phase of every periodic orbit, so it still applies after any number of future forks.

## Replay

The four-phase table replays exactly. A separate enumeration extends recurrent prefixes through width 100, checking 28,583 crops against the short-gap rules. The all-width bound uses the local argument and the branching weights, not extrapolation from that census.

```js
function next(A,B){
 const out=[];
 for(let start=0;start<2;start++){
  let x=start,C=0;
  for(let t=0;t<4;t++){C|=x<<t;x=(A>>t&1)^((B>>t&1)|x)}
  if(x===start)out.push(C);
 }
 return out;
}
function gaps(A){
 return next(A,0).map(B=>{
   let P=0,Q=B;
   for(let j=2;j<=40;j++){
     const tail=next(P,Q);if(tail.length!==1)throw Error("reset");
     P=Q;Q=tail[0];if(!Q)return j;
   }
   throw Error("table range");
 }).sort((a,b)=>a-b).join();
}
if(gaps(15)!=="5,5")throw Error("gap 5");
for(const A of [5,10])if(gaps(A)!=="21,21")throw Error("toggling");
for(const A of [3,6,12,9])if(gaps(A)!=="7,29")throw Error("adjacent");
let lo=1,hi=2;for(let j=0;j<60;j++){
 const r=(lo+hi)/2;
 if(r**(-8)+r**(-9)>1)lo=r;else hi=r;
}
let states=[[0n,1]], certificates=0;
for(let width=1;width<=100;width++){
 const bit=1n<<BigInt(width-1),mask=2n*bit-1n;
 const T=x=>((x<<2n)^((x<<1n)|x))&mask;
 states=states.flatMap(([x,p])=>{
   let a=x,b=x|bit;for(let j=0;j<p;j++){a=T(a);b=T(b)}
   return a===b?[[a,p]]:[[a,a===x?p:2*p],[b,a===x?p:2*p]];
 });
 for(const [x,p] of states){
   if(!x)continue;
   let y=x,together=0n;for(let j=0;j<p;j++){together|=y;y=T(y)}
   if(y!==x)throw Error("nonperiodic");
   let first=0;while(!(x>>BigInt(first)&1n))first++;
   const zeros=[];for(let j=first+1;j<width;j++)if(!(together>>BigInt(j)&1n))zeros.push(j);
   for(let j=1;j<zeros.length;j++){
      const g=zeros[j]-zeros[j-1];
      if(g<5||g===6)throw Error("gap");
      if(g===5&&j+1<zeros.length&&zeros[j+1]-zeros[j]!==21)throw Error("after 5");
   }
   certificates++;
 }
}
console.log({certificates,bitRate:Math.log2(hi),at100:states.length});
```
