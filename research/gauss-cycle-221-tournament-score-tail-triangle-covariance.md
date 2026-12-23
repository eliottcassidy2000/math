# Tournament score tails and cyclic-triangle deficit

Cycle 13/223, directory 000221. Source is cryptographic eavesdropper simulation; only the broad introductory theme of random-table fluctuations is used. Standalone random tournament mathematics, no oracle or attack procedure.

In a uniform n-vertex tournament put N=n-1, D_i=outdegree, X_k=#vertices D_i>=k, Z=cyclic triangle count. Let p=Pr(Bin(N,1/2)>=k), a=Pr(Bin(N-1,1/2)=k-1), b_j=Pr(Bin(N-2,1/2)=j), zero outside support.

## Exact laws
E X_k=np, Var(X_k)=np(1-p)-n(n-1)a^2/4.
For distinct i,j, D_i=U+B and D_j=V+1-B where U,V are independent Bin(N-1,1/2) and B fair independent. Conditional events independent, their two means differ by +a and -a, giving covariance -a^2/4. Different high thresholds have covariance -a_k a_l/4, opposite tails positive.

Cov(X_k,Z)=n N(N-1)(b_(k-1)-b_(k-2))/32.
Indeed E(Z|D_i=d)=C(N,3)/4+d(N-d)/2: a cyclic triangle through i uses opposite shores and has probability 1/2. The truncated expectation of D(N-D) is N(N-1)/4 times Pr(Bin(N-2,1/2)>=k-1), by choosing one success and one failure in ordered coordinates. Subtract p*N(N-1)/4, use the two-bit convolution for p, and multiply by n/2. Upper-tail vertices thus anticorrelate with cyclic triangles when k>(N+1)/2.

## Joint Poisson law
Take high and low integer thresholds k_n,l_n with n Pr(D>=k_n)->lambda_+>0, n Pr(D<=l_n)->lambda_->0. Then both counts converge jointly to independent Poisson variables of these means. Zero-rate cases follow from Markov.

For any r fixed named vertices condition on internal orientations. External outdegrees are independent Bin(n-r,1/2); internal shifts lie 0..r-1. Fixed shifts change either tail only by relative o(1). Proof: order-1/n tail forces threshold/(n-1)->1/2 by Chernoff and symmetry. Adjacent mass ratios for any fixed number of positions around threshold tend to 1. Sum any fixed L masses just inside tail to see threshold mass/tail <=1/L+o(1); then let L grow. Couple Bin(n-r) to Bin(n-1) with r-1 extra fair bits to sandwich external shifted tails. Uniformly over internal orientations the prescribed joint rare-tail probability is (1+o(1))p_+^u p_-^v with u+v=r. The two threshold sets are disjoint eventually; joint factorial moments are (n)_r times that probability. They converge to lambda_+^u lambda_-^v; Poisson factorial moments characterize the joint limit.

## Archive joins
- [Folded-score covariance reconstruction](https://github.com/eliottcassidy2000/math/commit/a73e61aeea7fef92953d3a84edef610d8bf08fe3): the shared edge supplies exactly the rank-one two-row covariance defect.
- [March tournament toolkit](https://github.com/eliottcassidy2000/math/commit/0abde714754a5741cff9bbff95dd05d9bc26abe4): flipping one named edge moves exactly two scores oppositely.
- [S84 binomial cancellation](https://github.com/eliottcassidy2000/math/commit/ef0740900bbd5484dc3b94f782cc6f77c94bbc9e): factorial moments now give the actual joint rare-count laws, not just a truncated alternating bound.
- [Peer weak triangle traps](https://github.com/eliottcassidy2000/math/commit/f26ea9d0c6ad5cb0d60650282426a4286f8e0a34): local exit counts complement exact score-tail covariance, not a deterministic escape proof.
