# Erdős #25: weighted prime envelopes beyond summable dividing gates

**PROVED.** A summable *weighted prime score* gives an activated natural-density upper bound without summing the reciprocals of its overlapping certificate moduli. The resulting squeeze proves natural density when the full rules fill the score superlevel in Haar measure. There are squarefree antichains realizing this situation for every choice of fine residues, but **every** covering by individually safe dividing tags has infinite total reciprocal mass. Safety can even mean containment only modulo Haar null sets. This is a sufficient criterion and a separation example, not a solution to [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## 1. Count the score, not the certificates

Let \(\mathcal P\) be a set of primes, \(a_p\) one residue modulo each \(p\), and \(w_p>0\) with \(\sum_p w_p/p<\infty\). On the profinite integers put
\[
 V(x)=\sum_{p\in\mathcal P} w_p1_{x\equiv a_p\bmod p},\qquad U=\{V>t\}.
\]
On positive integers count only activated local marks: \(V_*(n)=\sum_{p\in\mathcal P,\ p\le n}w_p1_{n\equiv a_p\bmod p}\). Suppose an arbitrary singleton rule \([r_m]_m\) carries prime witnesses \(S_m\subseteq\mathcal P\) satisfying
\[
 p\mid m,\quad r_m\equiv a_p\bmod p\ (p\in S_m),\qquad \sum_{p\in S_m}w_p>t.
\]
Then each activated rule hit satisfies \(V_*(n)>t\). Indeed all its witnesses have \(p\le m\le n\).

Write \(V_Y\) for the score through prime cutoff \(Y\). For \(X\ge1\) and \(\eta>0\), the number of activated hits through \(X\) is bounded by
\[
 \#\{1\le n\le X:V_Y(n)>t-\eta\}
       +\frac{X}{\eta}\sum_{p>Y} w_p/p .
\]
To see this, a hit not counted by the first term has activated tail \(>\eta\). The count of numbers in any one local residue with \(p\le n\le X\) is at most \(X/p\). Sum the weights and use Markov's inequality. The first term is a finite-periodic count. Its limiting proportion is at most \(\mu\{V>t-\eta\}\). Let \(Y\to\infty\), then \(\eta\downarrow0\). If \(\mu\{V=t\}=0\), the upper natural density of the activated union is at most \(\mu(U)\). If its full cylinders fill \(U\) a.e., finite subunions, whose activations change only finitely many integers, give the matching lower natural density. The survivor density is \(1-\mu(U)\).

For positive weights, the threshold hypothesis is automatic when \(\sum_{p\in\mathcal P}1/p=\infty\). On a finite prime prefix, write each independent Haar mark as \(C_pD_p\), where \(C_p\) is Bernoulli of parameter \(2/p\) and \(D_p\) is a fair independent bit. Condition on all \(C_p\) in the prefix and on the score outside it. With \(M=\sum C_p\), subsets of the \(M\) fair positions giving any one score are an antichain, since weights are strictly positive. The probability of any specified total is at most \(\mathbf E[2^{-M}\binom{M}{\lfloor M/2\rfloor}]\) by Sperner's theorem. As the prefix grows, \(M\to\infty\) almost surely by independence and divergence, so this bound goes to zero.

## 2. Divergent minimal certificates even with strict slack on every subface

Split consecutive primes into two alternating lists. From one list take a sparse infinite subsequence \(A=\{a_j:j\ge1\}\) with \(a_j>2^j\) and \(a_j\ge3\); in this section \(a_j\) denotes a prime, not a residue. From the other list choose disjoint finite blocks \(B_j\) of primes with reciprocal load in \([a_j,a_j+1]\). Both lists have divergent reciprocal sums, so the blocks can be chosen greedily. Use \(\mathcal P=A\cup\bigcup_j B_j\), all residues zero, and
\[
 \delta_j=2^{-j-4}/a_j,\qquad
 w_{a_j}=1-\delta_j,\qquad w_p=2\delta_j\quad(p\in B_j),\qquad t=1.
\]
The weighted expectation is finite: the \(A\)-part is bounded by \(\sum_j1/a_j\), and the other part by \(\sum_j2\delta_j(a_j+1)\). Also \(\sum_{p\in\mathcal P}1/p=\infty\). Each \(\{a_j,p\}\) for \(p\in B_j\) is a minimal positive witness, with every proper subset scoring *strictly* below one. These semiprime tags alone have divergent reciprocal mass:
\[
 \sum_j\sum_{p\in B_j}\frac1{a_jp}\ge\sum_j1.
\]

Other minimal witnesses may have proper subsets at exact score one. Only the displayed semiprime witnesses are used for the lower bound. A proper subface of one of these has positive conditional Haar probability of falling outside \(U\): clear finitely many unforced marks, then take the remaining expected score to be less than half the strict slack, and apply Markov. Fixing any additional finite congruence on primes outside \(\mathcal P\) does not change that conditional law.

## 3. Lift all minimal witnesses to actual antichain rules

Enumerate **all** finite minimal positive witnesses \(S\), not just the displayed pairs. Their cylinders \(C_S=[0]_{d_S}\), \(d_S=\prod_{p\in S}p\), cover \(U\) exactly because a strict superlevel has finite witnesses. Visit each \(S\) infinitely often. At stage \(j\ge2\) use finitely many fresh private banks of primes outside \(\mathcal P\), taking all moduli \(m=d_S\prod_{q\in J}q\) with \(J\) a \(j\)-subset of a bank. Prescribe only \(r_m\equiv0\bmod d_S\). The unused alternating list minus \(A\) has half the total reciprocal-prime load on \([Y,Y^2]\), up to \(o(1)\) as \(Y\to\infty\): alternating reciprocal sums differ by at most \(1/Y\), and the \(A\)-tail tends to zero. Thus the [uniform bank moment estimate](erdos25_open_gate_realization_no_moving_rank_erdos_20261211.md#2-a-same-scale-bank-has-a-uniform-positive-hit-probability) applies with a smaller fixed constant in the lower load bound. Explicitly, for fixed \(j\) and large \(Y\) the bank load is bounded below by a positive constant and above by one. The hit count has mean bounded below by a positive constant depending on \(j\), by choosing distinct primes in order. Its second moment is at most \(e^3\) by the compatible-pair bound, even for arbitrary fine residues. Cauchy–Schwarz gives a uniform positive bank success probability.

Take enough independent banks per stage for conditional success probability at least \(1/2\) inside \(C_S\). Disjoint private coordinates make the stages for each \(S\) independent conditional on \(C_S\); almost every point there hits infinitely often. All full rules lie in \(U\), so their union fills it a.e. The moduli are squarefree and incomparable: within a bank they have equal private rank, and between banks each has private primes missing from the other. This works for **every** assignment of the fine residues, and §1 gives natural density. In particular \(0<\mu(U)<1\), from one successful pair and the positive probability of keeping the whole score below one by clearing a finite prefix and applying Markov to the tail.

Now assign to each fine rule a containing residue cylinder of dividing modulus \(d\mid m\), required to lie in \(U\) up to Haar null sets. For a fine rule belonging to one of the displayed pair witnesses \(S=\{a_j,p\}\), its tag must retain both primes of \(S\); otherwise the strict-slack argument of §2 violates safety. It cannot have any other palette prime because it divides \(m\). Thus tags assigned to two different displayed pair witnesses are distinct. For a fixed displayed pair, the tags assigned to its rules cover \(C_S\) a.e., by the bank argument. Their reciprocal masses sum to at least \(1/d_S\), even counting each distinct tag only once. Summing over pairs proves divergence for every such assignment.

The dividing restriction is essential: arbitrary disjoint prefix cylinders covering \(U\) still have total mass \(\mu(U)\). A prefix cylinder containing a point of a rule may require extra primes not dividing the rule's modulus and need not have activated when that rule fires. The result also does not rule out approximate or enlarged envelopes. The open step for general input is to *derive* a useful score (or a substitute with a controlled arithmetic tail) from the rules rather than choosing one beforehand.

## Exact replay

The following finite check verifies the period count, the feasible minimal supports, the positive unsafe mass for all proper subfaces, and the integer tail inequalities. It yields 2,447 covered residues out of 15,015, six minimal supports, 24 subface tests and 360 inequalities. It does not replace the infinite argument.

```js
const P=[3,5,7,11,13], W=[56,60,16,16,8], h=64, L=P.reduce((a,p)=>a*p,1);
const score=m=>W.reduce((s,w,i)=>s+((m>>i)&1)*w,0);
const d=m=>P.reduce((a,p,i)=>(m>>i)&1?a*p:a,1);
const check=x=>{if(!x)throw Error("failed");};
const C=[];for(let m=1;m<1<<P.length;m++)if(score(m)>h&&P.every((_,i)=>!(m>>i&1)||score(m^(1<<i))<=h))C.push(m);
check(C.join(",")==="3,5,6,9,10,18");
const sum=(f)=>{let s=0;for(let m=0;m<1<<P.length;m++)s+=P.reduce((a,p,i)=>a*((m>>i&1)?1:p-1),1)*f(m);return s;};
const masks=x=>P.reduce((m,p,i)=>x%p===0?m+(1<<i):m,0);
let H=0; for(let n=1;n<=L;n++)H+=Number(C.some(m=>n%d(m)===0));
check(H===sum(m=>Number(score(m)>h)));
let checks=0;
for(const m of C)for(let u=0;u<1<<P.length;u++)if((m&u)===u){
 const misses=sum(v=>Number((v&u)===u&&score(v)<=h));
 check((misses===0)===(u===m)); checks++;
}
let inequalities=0;
for(let k=0;k<=P.length;k++)for(const eps of [1,4,8,16,32,64])for(const X of [2,19,121,795,L]){
 const K=(1<<k)-1; let big=0,fin=0,tail=0;
 for(let n=1;n<=X;n++){
  const m=masks(n);
  big+=Number(score(m)>h); fin+=Number(score(m&K)>h-eps);
  tail+=score(m&~K);
 }
 check(eps*big<=eps*fin+tail);
 check(tail*L<=X*P.reduce((a,p,i)=>a+(i>=k?W[i]*(L/p):0),0)); inequalities+=2;
}
console.log({period:L,covered:H,minima:C.length,subfaces:checks,inequalities});
```
