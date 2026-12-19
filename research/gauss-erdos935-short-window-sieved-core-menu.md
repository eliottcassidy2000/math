# Erdős 935: short-window sieve and a sparse core menu

Combine [the two-direction shell count](./gauss-erdos935-short-window-two-direction-core-count.md) with [Hardy's small-core pair sieve](./hardy-erdos935-pell-core-pair-sieve.md). Fix k and the retained fraction η>0. For starts in [X,X+H], 1≤H≤X, put D=H/√X. Their count is

    O_(k,η)( X^(1/5) + D^(4/5)/(log(2+D))^(1/5) ).

For every cutoff B≥1 the two independent estimates give X^(1/5)+D/√B+B²/log(2+B): the first two terms count a large cubic core on either site; the final term counts allowed small-core pairs, each of which has at most one solution in a dyadic interval. Choose B=max(1,D^(2/5)(log(2+D))^(2/5)). Thus one can use the Hardy logarithmic saving in a shorter window, instead of setting H=X before balancing.

There is a separate gain if the first named site is known to use a fixed menu of at most M cubic cores, where 1≤M. Use the cutoff only at the other site. The large-core count is unchanged. The small-core budget is at most O(MB) by exact Pell spacing, irrespective of whether the menu is an interval or has congruence structure. This gives

    O_(k,η)( X^(1/5) + M^(1/3) D^(2/3) )

by B=max(1,(D/M)^(2/3)). If D<M, use B<1 and count every case as large with the shell bound at unit scale; D≤M^(1/3)D^(2/3). In particular a fixed menu on a single site allows O(X^(1/3)) starts on a full dyadic band. A bounded menu at both adjoining sites is much sparser, O(1) per band. Neither restriction controls the unrestricted core menu or gives a pointwise limit.

The archive dictionary has three distinct roles here: the chord-cap dual slicing controls the floor loss, the exact Pell interval laws control multiplicity, and the marked terminal-menu technique controls how much information a constrained site actually removes.