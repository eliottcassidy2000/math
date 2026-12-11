# A uniform bilateral floor for Erdős #50 from short-interval prime counts

The critical totient law has very thin exceptional scales, but the mass on either side cannot be arbitrarily thin at interior points. For the log totient law mu (or the prime jumps a_p=(log(p/(p-1)))^alpha for 0<alpha<=1, selection probability 1/p), and every compact interval K in (0,infinity), for x in K and all sufficiently small h,
```
min(mu((x-h,x)), mu((x,x+h))) >= c_K h^(1/(1-theta)) / (log(1/h))^C.
```
Here any uniform lower prime-count exponent theta is admissible, meaning intervals [P,P+B P^theta] have at least c P^theta/log P primes for sufficiently large P, with fixed B,c>0. Partitioning into such intervals gives the same lower proportion in longer intervals of length at most proportional to P. Baker–Harman–Pintz's final lower-count inequality gives theta=0.525, hence the unconditional upper bound 40/19 on every interior one-sided upper local exponent. Runbo Li's [v8 preprint, Theorem 2](https://arxiv.org/html/2308.04458v8) gives the sharper 25/12 bound if using its lower counts for every theta>0.52 and passing to the limit. The conservative 40/19 uses [Baker–Harman–Pintz, The Difference Between Consecutive Primes II, final proof](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31).

This does not imply positive lower derivative (the exponent is larger than one) and does not establish the exact Baire-typical upper exponent. It rules out infinite upper local exponent even on exceptional interiors. The critical cancellation is to use one prime at early scales but aggregate *all* disjoint last-step prime labels once the allowed residual exceeds their local spacing.

## Greedy prime address until the last scale

It suffices to bound mu((y-h/4,y+h/4)) for y near x+h/2 or x-h/2. Start with a finite consecutive run of primes from a sufficiently large fixed cutoff through just before their cumulative sum reaches or crosses y. This is possible and uniformly finite for y in the given compact interval since sum_p a_p diverges when alpha<=1. Its deficit delta>0 is at most the next jump, so a larger, unused prime is available. Choose the cutoff so delta is initially uniformly small.

At an ordinary step, let P satisfy a(P)=delta. A prime just after P lies at distance O(P^theta), giving a new positive deficit O(delta^rho), where
```
rho=1+(1-theta)/alpha,   P asymp delta^(-1/alpha).
```
The step costs log(p-1)=(1/alpha)log(1/delta)+O(1) in matching-head probability. Successive primes are strictly increasing by construction. Put Lambda=log(1/h), t=log(1/delta). Continue these steps only while t<Lambda/rho + B_0, with fixed sufficiently large B_0. Each ordinary step satisfies t_next>=rho t-O(1), so there are O(log Lambda) steps. If t is the stopping value, the log cost of all earlier ordinary steps is at most
```
t/[alpha(rho-1)] + O(log Lambda) = t/(1-theta)+O(log Lambda).
```
If the stopped deficit is already <=h/16, no last prime is needed. The last ordinary input had t_old<Lambda/rho+B_0, so summing that input and all earlier ones instead bounds the total cost by
```
rho t_old/[alpha(rho-1)] + O(log Lambda)
   <= Lambda/(1-theta)+O(log Lambda).
```
This addresses even large accidental overshoots of the logarithmic contraction.

## Aggregate the final prime interval

Otherwise t<=Lambda+log 16. Choose all primes in [P,P+c h P^(alpha+1)] with c a small fixed constant, excluding a potential endpoint prime. This interval moves the deficit into (0,h/16) after its prime is added. Indeed the jump derivative has size P^(-alpha-1), so the deficit after adding such a prime is the difference a(P)-a(p). The interval length is at most a fixed proportion of P because delta>h/16. It is also at least a sufficiently large multiple of P^theta by the stopping condition t>=Lambda/rho+B_0. Hence there are >> h P^(alpha+1)/log P final choices. Each costs order P^-1, giving combined last-step factor >> h P^alpha/log P. The different final prime selections give disjoint events after fixing the rest of the head.

Apart from logarithmic losses, the total log cost is therefore bounded by
```
Lambda - t + t/(1-theta)
   <= Lambda/(1-theta)+O(1).
```
The same bound in the direct-stop branch was proved above. Prescribe every other prime absent through Y=c_1 h^(-1/alpha), beyond all selected primes. Mertens charges only log Y in probability. The independent tail above Y has mean O(Y^-alpha/log Y), and is at most h/16 with probability 1-o(1); by construction all matched heads and these tails lie in (y-h/4,y+h/4). Combining the factors proves the floor.

Archive prompts: sequential greedy CRT clique sampling (c4040290), the Sylvester Egyptian fraction iteration (f3775220), and the Collatz height-price loop (3af76700). They suggested stopping on the geometric defect while paying probability in a separate register, and postponing enumeration until the last-radius interval.
