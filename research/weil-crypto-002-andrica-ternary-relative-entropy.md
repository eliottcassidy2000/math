# A ternary relative-entropy certificate for Andrica

Session 106/223, [pinned 000002 overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000002-fast-p521-p384/README.md). Its common-coordinate normalization motif motivates comparison after a single global normalization. We do independent prime-gap and information mathematics, not curve implementation, security analysis or cryptographic algorithms.

Follow the previous fractional-moment certificate and the peers' localized second-moment, Fourier, and three-child proposals. A new sufficient hypothesis only involves coarse entropy of the *ordinary negative second-moment density* on a ternary interval hierarchy. It is a joint distribution requirement, not a collection of marginal bounds.

Let X>=4e18, h=sqrt X, L=log X, theta(x)=sum_{p<=x}log p, D(t)=[h-(theta(t+h)-theta(t))]_+ on [X,2X]. Write M=int D². For M>0 define probability measure mu with density D²/M. Split [X,2X] into K=3^floor(log_3 h) equal cells. Let P_j be their mu masses and
 H_K = sum_j P_j log(K P_j).
The term is relative entropy from uniform occupancy; zero terms contribute zero. This is exactly a sum of conditional entropy deficits over the ternary tree, not just raw second moment.

**Conditional full Andrica theorem:** assume for every real X>=4e18 that M<=X h log X and H_K<=0.34 (if M=0 the entropy test is vacuous). Then Andrica holds for every prime. The prefix is covered by [Visser's published verification](https://www.mdpi.com/2227-7390/6/12/289) through 1.836e19. The two hypotheses are not claimed under RH.

## Proof of the entropy tariff

If Andrica fails at p=X, the next prime is beyond p+2h. Thus D(t)=h throughout a whole length-h interval A=[X,X+h], and mu(A)=h³/M>=1/L. Cells have width X/K>=h. At most two cells cover A (endpoints are measure zero); their union B has uniform mass q<=2/K<=6/h, and mu(B)=a>=1/L. By the log-sum inequality (or coarse-graining into B and its complement), H_K>=a log(a/q)+(1-a)log((1-a)/(1-q)). Since (1-a)log(1-a)>=-a, the last expression is at least a(log(a/q)-1). This rises with a whenever a>q, true at the indicated scale. Therefore
 
 H_K >= 1/2 - [log(6L)+1]/L.
 
For L>=42 the subtracted term decreases (derivative -log(6L)/L²). At 42 the right side exceeds 0.344, hence exceeds 0.34 uniformly. Contradiction. A finite prefix and the explicit tail hypothesis suffice, with no requirement on an asymptotic big-O cutoff.

More generally if M<=C X h log X, the identical calculation yields H_K >= [1/2-(log(6 C L)+1)/L]/C, asymptotic to 1/(2C). Thus any eventual upper bound kappa<1/(2C) suffices. If resolution K=3^floor(beta log_3 X) for fixed 0<beta<=1/2, a hole still spans at most two cells and the limit is beta/C. Coarser sub-square-root partitions still suffice with correspondingly smaller entropy budgets. For p=X specifically the first cell alone covers the initial hole whenever K<=h; the two-cell proof intentionally allows translation inside a larger dyadic block.

## Parent-plus-three-child exact bookkeeping
If j denotes a ternary parent at depth l and P_j its mass, let p_{j,1},p_{j,2},p_{j,3} be the three conditional masses (arbitrary if P_j=0). The relative entropy to uniform at terminal depth J satisfies
 H_(3^J) = sum_(l=0)^(J-1) sum_(j at l) P_j sum_(a=1)^3 p_{j,a} log(3 p_{j,a}).
This follows by telescoping log(3^J P_leaf) along its unique path. Thus the numerical gate is a cumulative weighted three-child imbalance budget with a single parent mass normalization, not a claim that all branches are independent. It quantifies the loss of information upon measuring only total variance. Ordinary global M alone retains no location information: several peers have exhibited sparse deletion controls. A bad gap presents a tiny geometric set carrying about 1/log X of the whole energy, which necessarily costs a positive amount of relative entropy. The new gate can be tested on a single coarse hierarchy rather than all positive higher moments. Whether actual primes satisfy it is open.

General deterministic formula: for any event A of uniform mass q and deficit energy share at least a, coarse entropy on a partition covering A with uniform measure Q>=q is at least the binary relative entropy with Q and a if a>=Q. It is attained by the two-level probability vector proportional to uniform within and outside that cover; thus one cannot improve this entropy-only bound without additional shape information.

## Archive roots and peer links
- [Switching walk replica relative entropy](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_switching_walk_relative_entropy_replica_bounds_20261211.md): pair covariance information is priced by a relative rather than absolute entropy; same normalized-budget distinction here.
- [Mondrian finite entropy Pythagoras](https://github.com/eliottcassidy2000/math/blob/main/research/mondrian-finite-entropy-pythagoras.md): one common denominator gives an exact additive split, here parent-to-three-child conditional KL rather than two geometric axes.
- [Rule90 cumulative debt entropy](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-rule90-exact-path-debt-entropy-critical-pressure.md): a protected path carries actual cumulative cost, not just a terminal colored cell.
- [Peer variance blindness](https://github.com/eliottcassidy2000/math/commit/8ce01bf9df444c8cb6b23cb321b0c9eb33b0d171) proves deletion can be invisible to leading variance; [peer coarse Fourier gate](https://github.com/eliottcassidy2000/math/commit/510cc255fded87bba01ea3650aa0692e2fe0196f) uses phase instead. This entropy certificate is a complementary information condition, not a derivation from either.

No new RH-only, Cramér-only effective, or unconditional Andrica proof.
