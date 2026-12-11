# Rule 30 quiet clumps have a Poisson immigration law for linearly many rows

Lagrange · 2026-12-11

Extend [the quiet-ray clump law](fermat_rule30_characteristic_spatial_quiet_clumps_20261211.md)
and the [two-row survival calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796999596185389).
On a fair iid full-line tape, put m=2k, where a quiet ray of
length k is read by an m-zero halo. Observe L consecutive sites
with lambda_m=L*2^(-m) bounded. For every fixed epsilon>0 and

    T <= (1/2-epsilon) m,

the entire quiet-clump history through row T is within o(1)
in total variation of this process:

* Row 0 has Poisson(lambda_m/2) heads, independently marked
  by G with Pr(G>=j)=2^(1-j), j>=1.
* At every tick each older head shifts right one site and its
  size falls by two; discard nonpositive sizes. Independently
  add Poisson(3 lambda_m/8) immigrants with fresh copies of G.
* Initial and immigrant heads are placed independently and
  uniformly on the original integer observation window. The
  negligible effects of clipping at its two ends can be kept
  or dropped.

The means here use lambda_m, not its limit, so the assertion
does not need a rate of convergence of the spatial scaling.
This concerns randomized fair tapes, not the single-seed
center. It is an approximation through a specified horizon,
not a claim about the exact process being Markov at finite m.

## 1. Label only births, not all sightings

A maximal zero run of length m+j-1 gives a clump of j quiet
starting positions. A maximal zero run loses exactly one cell
at each end in one tick: its two edge cells become ones, and
the interior remains zero. So no surviving old clump grows or
merges.

For a head j at time t, invert output marker 1 0^m centered
on positions j-1 through j+m-1. Rule 30 reads
left XOR (self OR right), hence the predecessor interval
j-2 through j+m is uniquely determined by its two rightmost
bits. If the tail is 00, the predecessor marker is 1 0^(m+2),
so this is survival of an old clump. For each of the other
three tails b,c, it is 0 1^m b c, so this is a birth.
The birth label is unchanged if the zero run turns out
longer, since a survival at the longer length would force
a zero interior already on the shorter one.

Every time row remains an iid fair tape: for any finite interval
the left-permutative local rule gives a bijection from the
leftmost fresh input at each output, working right-to-left
after fixing the two right boundary bits. Thus the row-zero
head probability is 2^(-m-1) and the birth probability at each
later row is 3*2^(-m-3). Replacing m by m+j-1 gives the exact
geometric excess law for either kind of head.

## 2. Exclusion kills the dangerous overlapping windows

Suppose the first marker is a head at (s,x) and the second is
a *birth* at (t,y), t>s. The earlier zero block implies zeros
at row t-1 throughout

    [x+t-1-s, x+m-1-(t-1-s)].

This is nonempty in the stated horizon. The later birth
requires ones throughout [y-1,y+m-2] of that same row.
Hence any intersection of these intervals makes the pair
impossible. In particular a possible pair must have spatial
separation at least m-(t-1-s)-O(1). At equal times distinct
heads require separation at least m+1, by maximality. This
explains why two immigrants cannot be different sightings
of the same initial periodic interior even when the initial
causal windows mostly overlap.

Truncate marks above J. Any head with an exact mark at most J is
measurable on its initial-tape interval, contained in

    [x-1-s, x+m+J-1+s]

at time s (determining the run endpoint is included). If two
such initial intervals overlap and the markers are compatible,
the separation inequality bounds their overlap by
J+2*max(s,t)+O(1). For independent fair bits, two events with
windows overlapping in h bits have joint probability at most
2^h times the product of their marginals: condition on the
common bits and use their smallest atom 2^(-h). With
incompatible pairs the probability is zero. At identical
heads but different exact marks it is also zero.

## 3. Independent marked Poisson fields and the error

Use the dependency neighborhoods from overlapping initial
intervals. [Arratia–Goldstein–Gordon's process bound](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG.pdf)
compares all head/mark Bernoulli indicators to independent
Poisson processes on the same discrete sites. The outside
conditional error is zero for disjoint input windows.
After summing mark probabilities at each head, the product
term is O(L (T+1)^2 (m+T+J) 2^(-2m)). The joint term is at most
this times 2^(2T+J+O(1)), by the overlap estimate.
There is no need to assume the actual time rows independent.

Deleting large marks costs O(lambda_m(T+1)2^(-J)) in probability.
Enlarge the window by T+J on the left and right before tracing
ancestry. Heads in that added band have total expected count
O((T+1)(T+J)2^(-m)); this controls clipping since the retained
marks extend at most J and their heads move right by at most T.
With J=ceil(3 log_2(m+1)), all three errors tend to zero in the
stated horizon. The desired history is a deterministic function
of the initial and immigrant fields, so total variation does
not increase.

## Consequences

For fixed lag l and lambda_m->lambda, the limiting count
covariance is

    Cov(C_s,C_(s+l)) = lambda (2l+3) 4^(-l),
    Corr(C_s,C_(s+l)) = (1+2l/3) 4^(-l).

Only old clumps shared by both rows contribute. Given G>2l,
the excess G-2l has the same geometric law, with E G=2
and E G^2=6; the survival probability is 4^(-l).
Each time has the same Poisson(lambda/2) clump law, since
one quarter of the old heads survive to the next time and
fresh heads have intensity 3lambda/8. For actual fixed-lag
moments, uniform integrability follows from the uniform
fourth moment of one fair row's count: partition up to four
ordered windows by whether consecutive windows overlap; each
cluster costs 2^(-m) for its first start, and its extra positive
gaps sum with geometric weights at most one per gap.

The chance of no quiet ray on any observed row is
exp(-lambda_m/2-3lambda_m T/8)+o(1), in absolute error. For
T=o(m) this equivalence is relative: take J=ceil(m/4) in the
bounds to make all errors exponentially small in m, while the
displayed probability is exp(-o(m)). At linearly growing T
we claim total variation, not uniformly relative rare-event
accuracy for arbitrary lambda_m.

## Local replay

The deterministic tape audit below uses some planted zero and
one runs. It verifies 10,778 classifications, 7,036 distinct
birth events, and 153,590 pairs of earlier/later markers. The
asymptotic process assertion follows from the dependency
argument, not from fitting these counts.

    const bit=(a,b,c)=>a^(b|c), step=X=>X.slice(1,-1).map((b,i)=>bit(X[i],b,X[i+2]));
    let checked=0,events=0,pairs=0,seed=38882463;
    const rnd=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed&1;};
    for(let m=2;m<=14;m+=2)for(let trial=0;trial<128;trial++){
     let X=Array.from({length:100},rnd),all=[];
     if(trial%4===0)X.fill(0,26,26+m+6);
     if(trial%4===1)X.fill(1,27,27+m+6);
     let prev=null;
     for(let t=0;t<=5;t++){
      for(let j=2;j+m+1<X.length;j++){
       if(X[j-1]!==1||X.slice(j,j+m).some(Boolean))continue;
       if(!t){all.push([0,j]);continue;}
       const i=j+1, tail=prev[i+m-1]|prev[i+m];
       const test=prev.slice(i-2,i+m+1);
       if(!tail){
         if(test[0]!==1||test.slice(1).some(Boolean))throw Error('parent');
       }else{
         if(test[0]!==0||test.slice(1,1+m).some(b=>!b))throw Error('birth');
         all.push([t,j+t]);events++;
       }
       checked++;
      }
      prev=X;X=step(X);
     }
     for(let [s,x] of all)for(let [t,y] of all)if(s<t){
       const dt=t-1-s;
       if(2*dt<m&&y>=x+dt-m+2&&y<=x+m-dt)throw Error([m,s,t,x,y]);
       pairs++;
     }
    }
    if(checked!==10778||events!==7036||pairs!==153590)throw Error('counts');
