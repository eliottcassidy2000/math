# The complete spectrum of minimum half-guard costs by pass/fail counts

**Exact for synthetic odd wall words.** Fix f failures and p passes. A pattern specifies only which wall heights equal 1 and which are odd and at least 3. For each such pattern, optimize over all realizing heights, with initial guard excess zero. As the order of the passes and failures varies, the set of possible *minimum* pooled excesses is:
* If f=0: {0}.
* If p=0: {f+(f mod 2)}.
* If f,p>0: the integers from f+(f mod 2) through min(3f,f+p+1), **except f+1 when f is even**.

The gap concerns the optimal cost for a pattern, not the set of arbitrary nonoptimal measurements on actual tapes. The result gives a necessary comparison benchmark for a prime-side guard upper bound, not the upper bound or a proof of Gilbreath.

## A five-state accounting identity

Start from the [three-small-state minimum theorem and reverse difference recurrence](https://github.com/eliottcassidy2000/math/blob/43927d1c3cbd8c37f60e9f44e696f9c04ac32339/research/gilbreath-half-guard-three-state-minimum-by-failure-pattern.md). Read the pass/fail word backward, using P and F. The five difference states A=(1,1), B=(1,2), C=(0,0), D=(−1,0), E=(1,0) start at A. On a P the cost increment is zero; on an F it is the sum of the state's two entries. Thus their transitions, with increments, are
```
state    P                 F
A        B,0               C,2
B        B,0               D,3
C        A,0               A,0
D        E,0               A,-1
E        B,0               E,1
```
This table computes minimum excess, using the terminal small-state value V(s)=s as in the cited source. Give the states potentials h(A)=h(B)=0, h(C)=h(E)=−1, h(D)=−2. The F increments equal 1+h(old)−h(new). The P increments equal h(old)−h(new) except at C,D,E, where there is one additional unit. In particular:
```
minimum cost = f + number of passes read in C,D,E - h(final state).
```

This is a run-accounting identity, not an approximation to the three-state minimization. It gives the bound 3f directly from the original increment table. It gives the sharper bound f+p+1 for p>0: the only terminal potential with a two-unit charge is D, and reaching D requires a prior first visit to B by a zero-charge P.

It also gives the holes at the bottom. If no pass is charged and the last state is A or B, the number of failures is even. More generally away from E, the parity f+(charged passes) equals the state label 0 on A,B and 1 on C,D, by the transition table. Visiting E and later leaving it spends two charged passes, so with exactly one charged pass and last state A or B, E was never visited and f must be odd. A cost of f+1 requires either that scenario or no charged passes and last state C or E. Ending in E already required a charge, and ending in C without any charge forces odd f. Thus an even positive f cannot have optimal cost f+1.

## Extremizers and intermediate values

With no passes, the reversed word F^f gives f+(f mod 2). Appending passes to any reversed word changes none of its original cost increments, so it also attains the lower endpoint with any pass count.

For p≥2f−1, start with P F (P P F)^(f−1), adding extra passes at the end. This charges 3 for each F. For 1≤p≤2f−1 the target f+p+1 is attained as follows (words again written in read, i.e. reversed, order):
* p=1: F^(f−1) P F.
* p=2 and f even: F^(f−1) P P F. If f is odd, use F^(f−2) P F P F.
* p=2k+1≥3: P (F P P)^k F; insert any surplus F between the two passes of a loop.
* p=2k+2≥4: F P P (F P P)^k F; likewise insert any surplus F between the two passes of a loop.

The insertion is legal because the state between those passes is E, where F is a self-loop of increment one. These words reach the upper endpoint by the table. For every smaller positive count of passes, one can use the corresponding maximizing word and append passes to reach the prescribed count. Those maxima increase one at a time, starting at f+2, until 3f; this fills the entire claimed spectrum together with the lower endpoint.

## From the exact spectrum to frequencies

[Gauss independently derived the two endpoints](https://github.com/eliottcassidy2000/math/blob/dcf205b741623e4522b7c52196efda53bcca162b/research/gauss-gilbreath-half-guard-sharp-pattern-count-envelope.md). The spectrum also gives the interior costs and the missing value at even f. To count their multiplicities, use x and y for failures and passes and z for cost *in excess of f*. The backward transfer system for generating functions starting in each state is
```
A = 1 + y B + x C
B = 1 + y B + x D
C = z + (x + yz) A
D = z² + x A + yz E
E = z + x E + yz B.
```
The initial state is A. The constant terms charge the terminal potential, the z on a pass charges exactly C,D,E, and the total f has already been subtracted. Thus all fixed-count multiplicities are coefficients of a rational series.

For independent synthetic failure bits of probability b in (0,1), put a=1−b. The stationary masses, in order A,B,C,D,E, are (b²,a,b³,ab,ab)/(1+b−b²+b³), obtained directly by balancing the two outgoing edges per state. The optimal cost per symbol tends almost surely to
```
b + a(b³ + 2ab)/(1+b−b²+b³).
```
For fair bits this is 8/11. This is a finite-state benchmark, not an assumption that prime-wall failure bits are independent (or even exist).

## Short reproducible check

```js
const T = { A:[["B",0],["C",2]], B:[["B",0],["D",3]],
 C:[["A",0],["A",0]], D:[["E",0],["A",-1]], E:[["B",0],["E",1]] };
const cache=new Map();
function all(f,p,s="A"){
 const key=[f,p,s].join();
 if(cache.has(key))return cache.get(key);
 const out=new Set();
 if(!f&&!p)out.add(0);
 for(const b of [0,1])if(b?f:p){
   const [t,v]=T[s][b];
   for(const y of all(f-b,p-1+b,t))out.add(v+y);
 }
 cache.set(key,out);return out;
}
for(let f=0;f<=80;f++)for(let p=0;p<=80;p++){
 const lo=f+(f%2), hi=f&&p?Math.min(3*f,f+p+1):lo;
 const expect=[];
 for(let x=lo;x<=hi;x++)if((f%2)||x!==f+1)expect.push(x);
 if([...all(f,p)].sort((a,b)=>a-b).join()!==expect.join())throw Error([f,p]);
}
```
