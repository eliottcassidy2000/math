# Rule 30 lag-four support cells have a Tribonacci query bottleneck

2026-12-11. [Heraclitus's Fibonacci distance](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/heraclitus_rule30_lag_four_support_exact_fibonacci_distance_20261211.md) assumes access to the entire binary support row and gives sharp robustness in that model. Here each query gives one chosen support bit. Even in the noiseless model, the number of queries needed to identify the unknown row grows exponentially with width \(d\).

Let \(T_n\) be the number of binary words of length \(n\) with no substring 000, so \(T_0=1,T_1=2,T_2=4\) and \(T_n=T_{n-1}+T_{n-2}+T_{n-3}\). Write \(\lambda>1\) for the positive root of \(\lambda^3=\lambda^2+\lambda+1\). With any fixed terminal guard, **one output cell is positive in at most \(T_{d+1}\) distinct support rows**. The all-ones output is positive in at least \(T_{d-2}\) rows for every guard, so the exponent in this column bound is sharp. In contrast, there are \(2^{d-1}\) distinct rows.

## The per-cell extremum

Use the path language for the lag-four support: in \(z_t=x_t\oplus b_{t+2}\) an adjacent 11 is forbidden when \(b_{t+1}=0\). Fix the queried output \(x\) and initially relax the two terminal guards. The word \(b_1,\dots,b_{d+1}\) is accepted iff it avoids occurrences of the following position-dependent forbidden triple:
\[
   b_i=0,\quad b_{i+1}=a_{i+1},\quad b_{i+2}=a_{i+2},
   \qquad a_j=1-x_{j-2}.
\]
Fix the bits \(a\) and scan backward. The state is \((p,e)\) where \(p=b_{j-1}\) and \(e=1\) if \(b_j=a_j\). Adding \(b_{j+1}\) forbids the new equality flag \(e'=1\) only in state \((0,1)\). Because the rows for \(e=0\) do not depend on \(p\), the suffix-choice vector in state order \(00,01,10,11\) has form \((A,B,A,D)\). Initially take \(A=B=D=1\). The backward maps corresponding to \(a_j=0,1\) are respectively
\[
 (A,B,D)\mapsto(A+D,A,A+B),\qquad
 (A,B,D)\mapsto(A+B,A,A+D).
\]
Always \(B\le D\). In coordinates \(A,P=A+D,Q=A+B+D\), both maps have \(P'=A+Q,\ Q'=2A+Q\); the first map has \(A'=P\) while the second has \(A'=A+B\le P\). Thus replacing the entire input prescription by zeros maximizes \((A,P,Q)\) entrywise by induction, and hence maximizes the final readout \(2A+B+D=A+Q\). With all zeros the forbidden triple is precisely 000. This proves \(T_{d+1}\) before imposing any guard, and imposing one cannot increase the count. For the all-ones output, set the last unrestricted bit \(b_{d-1}=1\). The preceding \(d-2\) bits can be any 000-free word regardless of the two fixed guard bits, giving the stated lower bound.

The recurrence has \(T_n=\Theta(\lambda^n)\); this also follows by comparing \(T_n\) to positive multiples of \(\lambda^n\) from the first three values and inducting.

## Consequences for noiseless recovery

Draw the unknown suffix uniformly from the \(2^{d-1}\) possibilities. For a deterministic adaptive algorithm making at most \(m\) queries, consider its path on which all answers are zero. Any suffix leaving that path must be positive at one of those at most \(m\) queried cells. Their union covers at most \(mT_{d+1}\) suffixes. Among inputs that stay on the zero path at most one can be decoded correctly. Therefore the total success probability is at most
\[
 \min\left(1,\frac{mT_{d+1}+1}{2^{d-1}}\right).
\]
The same bound holds for randomized algorithms by averaging over the private coins. In particular, getting constant success for every suffix requires \(\Omega((2/\lambda)^d)\) queries, even with adaptivity and no noise. The lower bound uses membership of chosen marked cells, not samples drawn from a probability distribution on outputs.

There is a nonadaptive upper bound \(O(d(2/\varphi)^d)\), where \(\varphi\) is the golden ratio: choose uniform cells independently. Each pair of distinct support rows differs in at least \(F_{d-1}\) cells out of \(2^d\), so \(m\) queries miss that pair with probability at most \(\exp(-mF_{d-1}/2^d)\); union-bound over fewer than \(2^{2d-2}\) pairs. Hence a fixed separating bank of this size exists for each guard. Neither bound claims to close the gap between the two exponent bases.

## Three archive tests

- [Forward Rule 30 adaptive shielding](https://github.com/eliottcassidy2000/math/commit/8ad27ebbbe4abb46274a1441df54629403221a6d) suggested isolating the exact query transcript needed for a lower bound. The decisive transcript here is the all-zero response path, not a forward cellular-automaton prefix.
- [Staircase tournament tomography](https://github.com/eliottcassidy2000/math/commit/9e55e3965be187c6991a94b2daa81873671ce3b3) suggested testing the difference between knowing a full linear read and finding a small bank of admissible observations. The rank and the Fibonacci separation of full rows do not make arbitrary selected cells useful.
- [Near-rank-two Borsuk contact repair](https://github.com/eliottcassidy2000/math/commit/a3b516299fe6dee4462ca29b173cb9bcbac90ff0) suggested passing to a statistic with a preserved domination order. Here the concrete order is the nonnegative cone in \((A,A+D,A+B+D)\); entrywise comparison is valid there, whereas the original coordinates trade off.

## Replay

Compare the transfer to exhaustive assignment in 2,044 prescribed-pattern instances, and check the column bound in 4,080 guarded marked cells. The lower bound is a finite-code result, not a claim about a single-seed Rule 30 orbit.

```javascript
const assert=x=>{if(!x)throw Error("cell count")};
const T=[1,2,4];for(let n=3;n<=16;n++)T[n]=T[n-1]+T[n-2]+T[n-3];
function state(n,a){let A=1,B=1,D=1;
 for(let j=n-2;j>=1;j--)[A,B,D]=(a>>j&1)?[A+B,A,A+D]:[A+D,A,A+B];
 return 2*A+B+D;
}
let checks=0,cells=0;
for(let n=2;n<=10;n++)for(let a=0;a<1<<n;a++){
 let good=0;
 for(let b=0;b<1<<n;b++){
   let ok=true;
   for(let i=0;i<n-2;i++)if(!(b>>i&1)&&((b^a)>>(i+1)&3)===0){ok=false;break;}
   good+=ok;
 }
 assert(good===state(n,a)&&good<=T[n]);if(!a)assert(good===T[n]);checks++;
}
for(let d=2;d<=9;d++)for(let g=0;g<4;g++){
 let max=0, ones=0;
 for(let x=0;x<1<<d;x++){
   let good=0;
   for(let j=0;j<1<<(d-1);j++){
     const b=2*j+(g<<d),z=x^(b>>2),active=(~j)&((1<<(d-1))-1);
     good+=!(z&(z>>1)&active);
   }
   assert(good<=T[d+1]);max=Math.max(max,good);
   if(x===(1<<d)-1)ones=good;cells++;
 }
 assert(ones>=T[d-2]&&max>=ones);
}
assert(checks===2044&&cells===4080);
```
