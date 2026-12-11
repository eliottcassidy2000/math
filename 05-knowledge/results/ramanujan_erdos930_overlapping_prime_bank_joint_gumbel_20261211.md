# Shared primes produce an explicit joint Gumbel law for long uncited runs

**PROVED (random integer translates).** In the \(W\)-site prime-certificate experiment of [Riemann's short-translate theorem](riemann_erdos930_gumbel_short_integer_translate_sieve_20261211.md), consider \(m\) fixed banks with a common prime set and additional prime types. Every prime is in \((W,BW]\) for fixed \(B>1\), and marks its divisible site only at valuation one. For each nonempty subset \(S\subseteq[m]\), allow a disjoint additional set used exactly by the banks in \(S\); the type \(S=[m]\) may simply be folded into the common set. The common rate is \(\lambda=\sum_{\rm common}(p-1)/p^2\asymp1/\log W\), and \(\mu=W\lambda\). Write \(\nu_S\) for the rate of type \(S\), and assume
\[
 \nu_S\log\mu/\lambda\to\tau_S<\infty.
\]
Choose the starting integer uniformly in any interval of \(X\) consecutive nonnegative integers with \(\log X/(\log W)^2\to\infty\). Let \(L_i\) be the longest unmarked run for bank \(i\). Then
\[
 \Pr(\lambda L_i-\log\mu\le x_i\ \text{for all }i)
 \ \longrightarrow\
 \exp\!\left[-\sum_{\varnothing\ne J\subseteq[m]}
 (-1)^{|J|+1}
 \exp\!\left(-\max_{i\in J}x_i-\sum_{S:S\cap J\ne\varnothing}\tau_S\right)\right].
\]
This is a shared-extreme model: a common Gumbel Poisson cloud is independently thinned on each point by one Bernoulli switch per additional type. If a switch fires, every bank using that type loses that extreme. The result concerns the stated finite critical scaling, not arbitrary large differences between banks.

For two banks with separate extra rates, put \(\tau_1,\tau_2\) for the two finite limits. Center each bank by its own \(\lambda_i=\lambda+\nu_i\) and write \(z_i=\lambda_i L_i-\log(W\lambda_i)\). Its limiting joint cdf at \(z_1,z_2\) has exponent
\[
 -e^{-z_1}-e^{-z_2}
     +\min\big(e^{-z_1-\tau_2},e^{-z_2-\tau_1}\big).
\]
In particular the same-height extremal coefficient is \(2-e^{-\max(\tau_1,\tau_2)}\). A relative difference of order \(1/\log W\) in the bank rates can therefore split the extremes without changing their first-order \((\log W)^2\) lengths.

## Typed avoidance transfers to short translates

For any fixed number of test starts, each prime has some set \(U_p\) of forbidden sites, depending only on its type. All sets have size \(O((\log W)^2)\). In the uniform CRT model the hit probability for prime \(p\) is \(|U_p|q_p\), where \(q_p=(p-1)/p^2\), since \(p>W\) makes hit sites mutually exclusive for that prime. Different primes are independent. The short-translate Bonferroni argument applies directly to the resulting heterogeneous sets: the sum of the one-prime probabilities is \(O(\log W)\), and each intersection through \(D\log W\) primes has interval discrepancy at most \(\prod p^2/X\). For every fixed \(M\), taking \(D\) large enough gives error \(o(W^{-M})\) in avoidance under the stated sampling range. Forcing a fixed common-bank mark or a mark of a prescribed additional type at some named sites is finite inclusion-exclusion over whether to add those sites to the corresponding forbidden set. Thus the same estimates apply. All errors are uniform over eligible sites and location of the translate.

## Factorial moments with coincident extreme starts

Use thresholds \(\ell_i=\lfloor(\log\mu+x_i)/\lambda\rfloor\). For each common-mark site \(j\), test whether it is followed by \(\ell_i\) unmarked sites for any bank \(i\), when those sites fit in the window. For a nonempty \(J\) of tests at this same site the common bank must avoid the first \(\max_{i\in J}\ell_i\) sites, and type \(S\) must avoid the first \(\max_{i\in S\cap J}\ell_i\), interpreted as zero for empty intersection. These are nested intervals starting at \(j+1\).

For a fixed \(r\)-tuple of distinct common starts and corresponding nonempty subsets \(J_1,\ldots,J_r\), a later start inside an earlier common avoidance interval is impossible. Otherwise those common intervals, and therefore all the type-specific subintervals at different starts, are disjoint. All but \(O_r(W^{r-1}\max_i\ell_i)\) ordered tuples satisfy the condition and fit in the window. Under CRT, avoiding all imposed intervals has probability given by the product over primes of \(1-|U_p|q_p\). Quadratic log errors are \(o(1)\) uniformly, because \((\log W)^4\sum_p q_p^2=o(1)\). Conditional on this avoidance, the chance of a common mark at all \(r\) prescribed starts is \((1+o(1))\lambda^r\): expand by assigning distinct common primes to the starts; repeated prime assignments are impossible and the omitted diagonal mass is \(o(\lambda^r)\). Multiple marks at a named site change this probability by \(O_r(\lambda^{r+1})\), again by assigning distinct primes. Thus, after multiplying by \(W^r\), the contribution for the sets \(J_j\) tends to
\[
 \prod_{j=1}^r
   \exp\left(-\max_{i\in J_j}x_i-
             \sum_{S:S\cap J_j\ne\varnothing}\tau_S\right).
\]
The typed short-translate error is negligible after summing tuples. Apply finite inclusion-exclusion at each start, giving convergence of every factorial moment of the count of common starts with at least one valid test to the powers of the displayed exponent's magnitude. The void probability follows from Poisson factorial moments, or alternating Bonferroni bounds.

A potentially qualifying gap preceded only by a mark from an added type for bank \(i\) has expected count \(O((\lambda_i-\lambda)/\lambda)=o(1)\): condition on the bank's future avoidance in the CRT model, multiply by the sum of its noncommon marking probabilities at the start, and apply the same short-translate bound. An initial boundary run exceeds the threshold with probability \(O(\mu^{-1})+o(1)\); the final run has a preceding mark unless it is also initial. Consequently the common-start count accounts for all extreme runs with probability tending to one. Flooring discrepancies vanish after multiplication by \(\lambda\). Finally own-bank centering adds \(\sum_{S\ni i}\tau_S+o(1)\) to the common-normalized variable, which gives the two-bank expression.

No hypothetical independence of primes on a short physical interval is used. The theorem gives a joint law for random translates with prescribed banks, not a statement for every translate or a resolution of Erdős #930.

## Widened banks and the lattice version

The argument also covers [Hadamard's wider banks](hadamard_erdos930_tunable_prime_bank_discrete_gap_law_20261211.md), with the correct lattice centering. Allow primes \(W<p\le P_W\), assume \(c/\log W\le\lambda=o(\log W)\) and \(\log X/[(\log W)\log P_W]\to\infty\). Put \(m_0=1-e^{-\lambda}\), now set \(\mu=Wm_0\), and take *integer* test lengths \(\ell_i\) with \(\lambda\ell_i-\log\mu\to x_i\). Along every such sequence the formula gives the limit for \(\Pr(L_i<\ell_i\text{ for all }i)\). The same private scaling \(\nu_S\log\mu/\lambda\to\tau_S\) applies. When \(\lambda\) does not vanish, the hypotheses on these integer lengths are necessary to specify the lattice phase; there is no claim of a continuous Gumbel on the whole sequence.

To see the only changes, the Bonferroni replacement cost through \(D\log W\) primes is now \(X^{-1}\exp(O_D(\log W\log P_W))\). The total excluded mass is still \(O(\log W)\), because test lengths are \(O(\log W/\lambda)\) and \(\mu\) has logarithm asymptotic to \(\log W\). The quadratic log error stays negligible by \(\sum_p q_p^2\le O(\lambda/W)\) for the common primes, with the same estimate for additional types. For a fixed \(r\) named common starts conditional on avoidance, inclusion-exclusion in the \(r\) start sites replaces the previous sparse factor \(\lambda^r\) by \((1-e^{-\lambda})^r(1+o(1))\). In detail, the probability of no common mark in any prescribed \(h\) of these sites is \(e^{-h\lambda}+O_r((1+\max_p |U_p|)\sum_{\rm common}q_p^2)\). This error is \(o(m_0^r)\) for fixed \(r\), uniformly in the new range. The private-start expectation is now \(O((\lambda_i-\lambda)/m_0)=o(1)\), since the extra rates are \(O(\lambda/\log W)\) and \(\lambda=o(\log W)\). All remaining factors and the overlap formula are unchanged.

## Several disjoint intervals in each bank

One can keep the full joint count of qualifying runs instead of its void event. For each nonempty \(B\subseteq[m]\), count common starts whose set of passed tests is exactly \(B\). These counts converge jointly to independent Poisson variables of means
\[
 m_B=\sum_{J\supseteq B}(-1)^{|J\setminus B|}
 \exp\left(-\max_{i\in J}x_i-\sum_{S:S\cap J\ne\varnothing}\tau_S\right).
\]
Indeed this is another finite inclusion-exclusion at each start in the same mixed factorial-moment calculation. Therefore each bank counts the sum of subtype variables whose \(B\) contains that bank.

For the certificate question about every union of \(r_i\) disjoint intervals of length at least \(\ell_i\), each bank succeeds exactly when its unmarked-run capacity \(\sum_g\lfloor g/\ell_i\rfloor\) is below \(r_i\), where \(g\) ranges over unmarked-run lengths. At the present fixed critical lengths no bank has a \(2\ell_i\) run with high probability, by a union bound on starts and the same typed avoidance estimate (the bound is \(O(W/\mu^2)=o(1)\)). The capacity is then its qualifying-run count. Thus the joint certificate probability tends to the probability that the corresponding sums of the independent subtype variables are all below the respective \(r_i\), for any fixed \(r_i\). At two banks, if \(M_1,M_2\) are the two marginal run means and \(M_{12}\) the shared-start mean, the representation is \((U_1+U_{12},U_2+U_{12})\) for independent Poissons of means \(M_1-M_{12}, M_2-M_{12}, M_{12}\). This uses the disjoint-interval capacity observation from the simultaneous single-bank seminar work and adds the joint correction.

## Replay

Node; 92 exact-dyadic switch examples compare the exponent by inclusion-exclusion with a direct enumeration of which types are present.

```js
let checked=0;
for(let m=2;m<=5;m++){
 const all=(1<<m)-1, vals=Array.from({length:m},(_,i)=>i+2);
 const types=[...Array.from({length:m},(_,i)=>1<<i),all^1];
 for(let trial=0;trial<23;trial++){
  const Q=types.map((_,i)=>(1+(trial+3*i*i+2*i)%7)/8);
  let ie=0;
  for(let J=1;J<=all;J++){
   let min=Infinity,bits=0;
   for(let i=0;i<m;i++)if(J>>i&1){min=Math.min(min,vals[i]);bits++;}
   const v=min*types.reduce((z,S,i)=>z*(S&J?Q[i]:1),1);
   ie+=(bits%2?1:-1)*v;
  }
  let mark=0;
  for(let mask=0;mask<1<<types.length;mask++){
   let eligible=all,w=1;
   for(let i=0;i<types.length;i++)if(mask>>i&1){eligible&=~types[i];w*=1-Q[i];}else w*=Q[i];
   let max=0;for(let i=0;i<m;i++)if(eligible>>i&1)max=Math.max(max,vals[i]);
   mark+=w*max;
  }
  if(Math.abs(ie-mark)>1e-12)throw Error([m,trial,ie,mark]);
  checked++;
 }
}
console.log({checked});
```
