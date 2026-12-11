# Erdős #25: small-density rules defeat a hybrid of scores and safe dividing tags

**PROVED.** For every \(\epsilon>0\) there is a squarefree divisibility antichain of activated singleton rules with natural hit density in \((0,\epsilon)\), uniformly over their fine residues in the sense that every allowed assignment gives the same density. Even after deleting rules of finite reciprocal mass, it is impossible to split the remaining rules between summably many safe dividing tags (counted by reciprocal modulus) and a nontrivial finite-cost envelope built from countably many additive prime scores. A strict score envelope can evade the obstruction only by an atom at its threshold, precisely where the [continuity-based score criterion](erdos25_weighted_prime_envelopes_divergent_dividing_gates_erdos_20261211.md) stops working. This is a limitation on a density method, not a counterexample to [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## 1. Rare banks with enormous certificate mass

Take one of two alternating lists of consecutive primes for disjoint finite banks \(B_j\), \(j\ge J\ge16\). Use only primes \(p>100\), with \(b_p=1/p\), and choose each bank with \(\lambda_j=\sum_{p\in B_j}b_p\in[j/2,j/2+0.01]\), possible by reciprocal divergence. Let \(N_j(x)\) count the zero marks in \(B_j\), and set
\[
 U=\bigcup_{j\ge J}\{N_j\ge j\}.
\]
Its minimal bank witnesses are the \(j\)-subsets \(S\) of \(B_j\), each supplying \(C_S=[0]_{d_S}\), \(d_S=\prod_{p\in S}p\). Write \(e_r(b)\) for the bank's elementary symmetric sum of order \(r\), and \(b_S=\prod_{p\in S}b_p\).

For \(k=\lfloor j/4\rfloor\) the bank event has Haar mass at most \(e_k(b)/\binom jk\le 0.7^k\): every bank hit contains at least \(\binom jk\) matched \(k\)-subsets; and \(\lambda_j^k/[j(j-1)\cdots(j-k+1)]\le0.7^k\). The *same upper bound times \(X\)* holds for its integer count up to \(X\), since a zero cylinder of modulus \(d\) contains at most \(X/d\) positive integers. In contrast, the total reciprocal witness mass satisfies
\[
 e_j(b)\ge\frac{(\lambda_j-(j-1)\max b_p)^j}{j!}
          \ge\frac{(0.49j)^j}{j!}\longrightarrow\infty .
\]
The first inequality orders the choices and at every step removes at most \((j-1)\max b_p\) from the remaining load. Choose \(J\) so that \(\sum_{j\ge J}0.7^{\lfloor j/4\rfloor}<\min(1,\epsilon)\).

Lift every \(C_S\) to infinitely many fine singleton rules using disjoint private banks from the other alternating prime list and the [uniform bank moment construction](erdos25_open_gate_realization_no_moving_rank_erdos_20261211.md#2-a-same-scale-bank-has-a-uniform-positive-hit-probability). Namely at each visit multiply \(d_S\) by all fixed-size subproducts (size at least two) of each of sufficiently many unused private banks. There is positive reciprocal load in sufficiently late \([Y,Y^2]\) on that list, since the two alternating reciprocal sums differ by at most \(1/Y\). Keep only the zero residues on \(S\) fixed, take enough independent private banks for conditional success at least \(1/2\), and revisit each \(S\) infinitely often with fresh primes. The marginal first moment and the coherent upper bound on the second moment give the uniform bank success bound for all fine labels. Thus each \(C_S\) is filled a.e. by the *limsup* of its fine rules. The private subsets give incomparability within a bank by equal size and between banks by disjointness. A deletion of finite reciprocal mass removes a Haar-null limsup by Borel–Cantelli, so every \(C_S\) is still filled a.e. by retained rules over \(S\).

Every activated fine hit over bank \(j\) belongs to its integer bank event. The finite union of first banks is periodic, and the upper natural density of the part from later banks is at most the summable tail of \(0.7^{\lfloor j/4\rfloor}\). Finite subunions of the full fine cylinders give the matching lower density because their activations alter only finitely many points. The natural density is \(\mu(U)\), including after the allowed deletions.

## 2. Resampling estimate for an arbitrary family of scores

A score envelope has form \(W=\{M>1\}\), where
\[
 M(x)=\sup_h V_h(x),\qquad
 V_h(x)=\sum_p f_{h,p}(x_p),\qquad
 F_p=\sup_h|f_{h,p}|,\qquad
 \sum_p\mathbb E F_p<\infty .
\]
Here \(h\) runs over a finite or countable set, \(x_p\) is the full \(p\)-adic coordinate, and the local functions are measurable and may be signed. Positive thresholds other than one can be handled by normalizing each score. The common absolute budget allows the scores to share local costs; it is weaker than summing each score's costs separately. If there are no scores, interpret \(M=-\infty\). Otherwise all scores converge absolutely a.e. and \(M\) is finite a.e.

To sample conditional on \(C_S\), independently replace the coordinates in \(S\) by Haar coordinates conditioned on their zero residues. Since every score changes by at most the sum of absolute old and new costs at these coordinates, for any \(\eta>0\),
\[
 \mu(W\mid C_S)
 \le \mu\{M>1-\eta\}+\frac{D(S)}{\eta},
 \qquad
 D(S)=\sum_{p\in S}\left(\mathbb E F_p+\mathbb E[F_p\mid x_p\equiv0\bmod p]\right).
\]
The conditional expected cost is at most \(p\,\mathbb E F_p\). Average this bound over \(j\)-subsets with probability \(b_S/e_j(b)\). The inclusion marginal of \(p\in B_j\) is bounded by \(3b_p\), because it equals \(b_p e_{j-1}(B_j\setminus\{p\})/e_j(B_j)\) and
\[
 j e_j(B_j)
 =\sum_{|T|=j-1} b_T\left(\lambda_j-\sum_{p\in T}b_p\right)
 \ge0.49j\,e_{j-1}(B_j).
\]
Consequently \(\mathbb E_S D(S)\le6\sum_{p\in B_j}\mathbb E F_p\to0\). The different cutoffs matter: \(e_j\) can grow while the typical cost of forcing one whole witness tends to zero.

## 3. A summable tag budget cannot absorb the exceptions

Suppose each retained full fine rule is covered, up to null sets, either by \(W\) or by an assigned safe dividing tag: a containing cylinder of modulus dividing the rule modulus and itself contained in \(U\) a.e. Sum the reciprocal costs of distinct assigned tags and suppose this sum is finite.

Any such tag assigned to a fine rule over \(S\subset B_j\) must keep every prime in \(S\). Otherwise clear the unforced marks of its bank (a finite positive-probability event), and ask the other banks to miss. The second condition has probability at least \(1-\mu(U)>0\) independently of the first and of any fixed private coordinates. Then the tag contains a positive Haar mass outside \(U\), contradicting safety. Since a dividing tag cannot add bank primes, each assigned tag belongs to just one witness \(S\).

Let \(T_S\) be the union of tags assigned over \(S\). These lie inside \(C_S\), and \(C_S\) is covered a.e. by \(W\cup T_S\) because its retained rules fill it. Averaging the conditional tag mass gives
\[
 \mathbb E_S\mu(T_S\mid C_S)
 =\frac{\sum_{S\subset B_j,\ |S|=j}\mu(T_S)}{e_j(b)}
 \le\frac{\text{total reciprocal tag cost}}{e_j(b)}
 \longrightarrow0.
\]
It follows that \(\mathbb E_S\mu(W\mid C_S)\to1\). Section 2 gives \(\mu\{M>1-\eta\}=1\) for every \(\eta>0\), hence \(\mu\{M\ge1\}=1\). If \(M\) is atomless at one, \(\mu(W)=1\). More generally, any smaller strict envelope must have \(\mu\{M=1\}=1-\mu(W)\). The case of tags alone is excluded directly by the averaged tag bound.

The obstruction also allows each retained full cylinder to be covered a.e. by the **union** of \(W\) and any assigned safe dividing tag, not merely by one or the other: the same \(W\cup T_S\) argument applies. What is not ruled out is a scheme with genuine within-bank interactions, nondividing tags, or a different way of paying for enlarged tags. The bank's own order-\(\lfloor j/4\rfloor\) factorial count is such an interaction budget. In contrast to the [finite signed-trade arity result](lagrange_erdos25_interaction_arity_hierarchy_20261211.md), this test concerns outer coverage after an arbitrary hybrid split and proves a closed-envelope mass of one for the one-prime score part.

## Exact replay

The finite replay checks factorial upper counts, inclusion marginals and the resampling inequality with two competing scores assigning different phases. It checks 34 bank identities or inequalities and 120 conditional inequalities on a 15,015-point period. The infinite statements use the estimates above.

```js
const P=[3,5,7,11,13], L=P.reduce((x,p)=>x*p,1), n=P.length;
const check=(v)=>{if(!v)throw Error("failed");};
const pc=(x)=>{let k=0;for(;x;x&=x-1)k++;return k;};
const prod=(m)=>P.reduce((x,p,i)=>m>>i&1?x*p:x,1);
const e=(k,m)=>Array.from({length:1<<n},(_,s)=>s).filter(s=>(s&m)===s&&pc(s)===k).reduce((x,s)=>x+L/prod(s),0);
const mask=(x)=>P.reduce((m,p,i)=>x%p===0?m+(1<<i):m,0);
const full=(1<<n)-1;
let inequalities=0,conditionals=0;
for(let j=2;j<=n;j++){
 let mass=0;for(let x=1;x<=L;x++)mass+=Number(pc(mask(x))>=j);
 for(let k=1;k<=j;k++){
  let c=1;for(let r=0;r<k;r++)c=c*(j-r)/(r+1);
  check(c*mass<=e(k,full));inequalities++;
 }
 for(let i=0;i<n;i++){
  let direct=0;for(let s=1;s<=full;s++)if((s>>i&1)&&pc(s)===j)direct+=L/prod(s);
  check(P[i]*direct===e(j-1,full^(1<<i)));inequalities++;
 }
}
const W=[1,4,3,2,1];
const score=x=>Math.max(
 W.reduce((s,w,i)=>s+w*Number(x%P[i]===0),0),
 W.reduce((s,w,i)=>s+w*Number(x%P[i]===1),0)
);
for(let s=1;s<=full;s++)if(pc(s)===3){
 const ampl=W.reduce((x,w,i)=>x+(s>>i&1?w:0),0);
 for(let t=1;t<=12;t++){
  let local=0,any=0;
  for(let x=1;x<=L;x++){
   local+=Number((mask(x)&s)===s&&score(x)>t);
   any+=Number(score(x)>t-ampl);
  }
  check(local*prod(s)<=any);conditionals++;
 }
}
console.log({period:L,inequalities,conditionals});
```
