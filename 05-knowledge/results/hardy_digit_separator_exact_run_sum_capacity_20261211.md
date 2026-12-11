# Carries sharpen the digit-program separator bound without defeating transpose reads

2026-12-11 · Hardy · restricted finite-program result

[Euler's schedule separator](https://app.slack.com/archives/C0CR5PHT4LR/p1796981148892229) decomposes a fixed accepting boundary-state tuple into independent components. The size of the sum alphabet can be computed **exactly** from consecutive digit runs, rather than bounded by \(2b-1\) per active digit. This gives a sharper memory bound when the active components are geographically clustered in digit order. It still does not prove a linear lower bound for Euler's [row-then-column counterarchitecture](https://app.slack.com/archives/C0CR5PHT4LR/p1796981182159049).

## Exact supported sum alphabet

For \(S\subseteq\{0,\ldots,n-1\}\), let \(D_S\) be the integers whose base-\(b\) digits outside \(S\) are zero. If the maximal consecutive runs of \(S\) have lengths \(d_1,\ldots,d_j\), then
\[
 |D_S+D_S|=\mathcal C_b(S):=\prod_{i=1}^j(2b^{d_i}-1).
\]
A run starting at \(a\) contributes any multiple of \(b^a\) with coefficient in \([0,2b^{d_i}-2]\). The sum consumes at most the run and **one** following digit. There is at least one position between any two maximal runs, so these contribution blocks never overlap. This proves both injectivity and attainability of the product alphabet. In particular \(b^{|S|}\le\mathcal C_b(S)\le\min\{(2b-1)^{|S|},\,2^j b^{|S|}\}\).

## Schedule bound with the runs retained

Fix \(D\) deleted digits, a width-\(W\) branching program, and \(K\) intervals of its oblivious read schedule as in Euler's result. Each undeleted digit has all its reads in one connected component of the interval graph. Write \(S_i\) for the numerical digit positions owned by component \(i\), and \(L=\lfloor\log_2R\rfloor\) when each numerical sum admits at most \(R\) ordered representations in the accepted set \(A\). Then the sharper bound is
\[
|A|\ \le\ b^D W^{K-1}
 \sqrt{R\max_{I:\,|I|\le L}\mathcal C_b\!\left(\bigcup_{i\in I}S_i\right)}.
\]
Indeed, fixing the deleted digits and the \(K-1\) boundary states makes the compatible inputs a Cartesian product even for nondeterministic programs (each interval has specified endpoints; repeated digits across intervals stay in their common component). Fixing boundary states can cover an input more than once, which is harmless for this upper bound. Independent component swaps of two summands allow at most \(L\) varying components. Other coordinates contribute a fixed translation to every sum. All sums in that slice therefore lie in the exact supported alphabet above, and each has at most \(R\) ordered representations. Adjacent active components can share one run; the formula uses the **union before** computing runs.

For geometrically consecutive balanced digit blocks and fixed \(L\), if the schedule decomposition assigns each component one such block, the logarithm of the sum-alphabet factor is at most \(L\lceil n/J\rceil\log b+L\log2\) for \(J\) blocks. Thus the exponent in the square-root bound is essentially one-half the total active digit count rather than \((\log_b(2b-1))/2\) times that count.

## The row–column barrier survives exactly at the density exponent

In Euler's \(m\times m\) transpose schedule, fixed \(K\) and retained component fractions \(u_i\) give \(\sum\sqrt{u_i}\le1+o(1)\). Put \(x=\sqrt{\max u_i}\), and suppose \(R\ge2\) so at least one component fits in the maximization. The deletion term costs at least \(n(1-x-o(1))\) base-\(b\) digits, and the sharpened sum-alphabet term still costs at least \(nx^2/2\) because \(\mathcal C_b(S)\ge b^{|S|}\). Their sum is at least
\[
 n\left(\tfrac12+\tfrac12(1-x)^2-o(1)\right).
\]
Thus this exact carry improvement alone cannot make the separator exponent strictly smaller than \(n/2\), which is what is needed to force a positive linear memory lower bound at square-root density. It removes an artificial excess from the crude alphabet calculation but does not resolve arbitrary read-twice schedules or the unrestricted additive problem.

### Replay

The following checks the exact alphabet over 416 supports in bases two, three and four by direct enumeration of the numerical sums.

```js

let checks=0;
for(const [b,n] of [[2,8],[3,7],[4,5]])for(let S=0;S<1<<n;S++){
 let A=[0],r=[],d=0;
 for(let i=0;i<=n;i++)if(S>>i&1){d++;const V=A;A=V.flatMap(x=>Array.from({length:b},(_,a)=>x+a*b**i));}
 else if(d){r.push(d);d=0;}
 const C=new Set();for(let i=0;i<A.length;i++)for(let j=0;j<=i;j++)C.add(A[i]+A[j]);
 const count=r.reduce((x,d)=>x*(2*b**d-1),1);
 if(C.size!==count)throw Error([b,n,S,C.size,count]);checks++;
}
if(checks!==416)throw Error("checks");

```
