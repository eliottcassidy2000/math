# A marked Chan–Pak clock test with a precise Schanuel gate

[Chan and Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf) asks whether ordinary tournament Hamilton-path counts realize every odd positive integer except 7 and 21. Nothing below resolves that spectrum question. It instead gives an exact test for a marked clock defined from actual Hamilton counts, and an explicit case where the ordinary count loses the test.

## Prime vectors, reciprocal clocks, and what Schanuel supplies

Write the strong components of a tournament in their forced topological order. Every Hamilton path visits them in that order, with one Hamilton path inside each component, and all choices concatenate. Thus h(T)=∏ h(T_i). For a component with H_i=h(T_i)>1, let m_i be its vector of valuations at the primes in the finite collection of H_i, and attach the angular frequency ω_i=1/log H_i. Omit H_i=1; it is not a clock. This is a chosen marked diagnostic, not a canonical shtuka invariant.

Write m_i=e_i u_g with u_g primitive integral and e_i positive, using one label g for each distinct primitive ray. Then
```
Σ_i c_i ω_i = 0   iff   Σ_(i in g) c_i/e_i = 0 for each g,
```
for all rational c_i, under the logarithm-algebraic-independence consequence of complex Schanuel. The reverse implication holds without any transcendence theorem. For the forward implication, let X be the tuple of log primes. Unique factorization gives rational independence of X and exp(X) is algebraic, so Schanuel gives algebraic independence of X. Distinct reciprocal linear forms 1/(u_g·X) are linearly independent as rational functions: multiply a relation by all distinct linear factors and restrict to a generic point on the hyperplane of one factor. All others drop out except the coefficient of that reciprocal. Thus the only possible relations come from individual rays, as claimed.

The same answer is unconditional if the logarithms involved have rational span of dimension at most two. Dimension one is immediate. In dimension two take a basis consisting of logs of two multiplicatively independent positive rationals from the chart. Their ratio is transcendental by Gelfond–Schneider: if it were algebraic irrational, raising one algebraic base to that power would give the other algebraic base. Your rational-function test after dividing both variables by one basis logarithm is now just a rational function at a transcendental point. In particular the number of independent reciprocal clocks can exceed the additive log rank even in this unconditional case.

[OpenAI's Schanuel manuscript](https://github.com/openai/math/tree/main/preprints/Schanuels-conjecture-December-11-2026) presents a proof via arithmetic monodromy and fine/coarse comparison sheets. Its [formalization scope](https://github.com/openai/math/blob/main/lean/docs/382.md) lists a separate complex log-independence Comparator statement. This note specifies precisely where that consequence is used and does not claim to have rerun or independently audited the source proof. The marked diagram below needs only that consequence, not a general period or monodromy theorem.

## Exact phase closure: a saturated finite-rank model

Set E_g=lcm_(i in g) e_i. Under the same conclusion, the flow t→(tω_i mod 1)_i is dense in the product of one circle per ray, embedded by the integer coordinates E_g/e_i for that ray. The base frequencies 1/(E_g log a_g), where log a_g=u_g·X, are rationally independent by the reciprocal test above. Averaging each nonzero integer character along the flow tends to zero, giving density on the base torus. Since gcd_i(E_g/e_i)=1, the embedding is primitive; its q-torsion gives exactly q^(number of rays) compatible phase tuples on the q-grid. This does not bound the first hitting time at a prescribed tolerance.

## Two equal Chan–Pak counts that the marked test separates

There are two 12-vertex boards, both with exactly three strong components and total Hamilton count 225. Use the following component Hamilton counts:
```
board A: 3, 5, 15  (component orders 3, 4, 5)
board B: 3, 3, 25  (component orders 3, 3, 6).
```
The prime valuation vector of the total is (2,2) for both, at primes 3 and 5. But the component rays are (1,0),(0,1),(1,1) for A, and only (1,0),(0,1) for B. Hence the two marked closures have q³ versus q² compatible grid tuples. This particular separation is entirely unconditional (the logarithm span has dimension two). Identical total, total order and number of strong components therefore do not determine the marked clock.

The local witnesses below use zero-based vertices and list outgoing neighbors. Form each board by orienting all intercomponent edges forward. The replay verifies strong connectivity and counts, without assumption on the rest of the spectrum.
```js
const boards=[[[2],[0],[1]],[[3],[0],[0,1],[1,2]],[[4],[0,3],[0,1],[0,2],[1,2,3]],[[1,4,5],[3],[0,1],[0,2],[1,2,3],[1,2,3,4]]];
for(const [i,A] of boards.entries()){
 const n=A.length,L=1<<n;for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(Number(A[a].includes(b))+Number(A[b].includes(a))!==1)throw Error("not a tournament");
 for(let a=0;a<n;a++){const S=new Set([a]),Q=[a];for(let k=0;k<Q.length;k++)for(const b of A[Q[k]])if(!S.has(b)){S.add(b);Q.push(b);}if(S.size!==n)throw Error("not strong");}
 const dp=Array.from({length:L},()=>Array(n).fill(0));for(let a=0;a<n;a++)dp[1<<a][a]=1;
 for(let m=1;m<L;m++)for(let a=0;a<n;a++)for(const b of A[a])if(!(m>>b&1))dp[m|1<<b][b]+=dp[m][a];
 if(dp[L-1].reduce((x,y)=>x+y)!==[3,5,15,25][i])throw Error("wrong count");
}
```

## Why this is a boundary for the shtuka direction

The transferable piece is *recover a marked integral relation lattice, then retain it through phase transport*. The source proof likewise needs the same marking on the fine and coarse sheets, but the lattice test proved here only treats commutative scalar charts. It cannot identify the ordered transitions of a Frobenius-semilinear frame. Even with the identity automorphism, take the integral matrices A=diag(2,1), B=I+E12, C=I+E21. Products ABC and ACB have the same factor determinant marks and total determinant 2, but traces 5 and 4. Thus ordered matrix contraction cannot be recovered from even complete scalar determinant clocks. This is a finite obstruction to a proposed transfer, not an obstruction to constructing absolute shtukas.

A next concrete test is to carry independently marked off-diagonal transport on two adjacent Frobenius steps and compare its ordered contraction before and after discarding the marks. On the tournament side, the [historical near-join window](https://github.com/eliottcassidy2000/math/blob/de52befa0aee280e740bc9ba8d700d5a65847d76/07-reflections/partners-windows-and-bands-analogies-for-the-completeness-of-the-hamiltonian-path-spectrum-klein-20261102.md) identifies the missing constructive quantity: the distribution of the rooted insertion coefficient at fixed H, rather than a further scalar transcendence test.
