# Stronger stochastic Gilbreath memory exponent from shared randomness

In the [approximate all-history cut](https://github.com/eliottcassidy2000/math/commit/e722e177b4fcf35b0d0f0fa60d1bcc19dde6347a), replace the channel-capacity lower bound by the cost of a common state that makes both sides independent. Put lambda=1-2q and h=h_2. The improved bound is

    log_2 D >= (C(q)-o(1)) log_2(1/epsilon)
    C(q)=1+h(q)-2h((1-sqrt(|lambda|))/2).

This is a stochastic-mixture lower bound in the iid cap-two process. No upper bound at this exponent is claimed.

As before choose a dyadic cut and retain L paired bits, with the gate's probability 2^(-L). On conditioning, the true law is L independent pairs (X_i,Y_i) of fair bits of sign correlation lambda; the approximate law is within delta=2epsilon*2^L TV. In the approximate joint law, the full two blocks are independent given the state W with at most D values. Define A_i(W),B_i(W) as the conditional sign means. Their product has expectation equal to the i-th pair's sign correlation, so E(A_i B_i) differs from lambda by at most 2delta.

Let F(u)=1-h((1-sqrt(u))/2), 0<=u<=1. This is increasing and convex: in nats times 1/ln(2), its power series is sum_{k>=1} u^k/[2k(2k-1)]. Jensen across the two sides and W, followed by (A_i^2+B_i^2)/2>=|A_i B_i|, yields

    H(X_i|W)+H(Y_i|W) <= 2[1-F(max(0,|lambda|-2delta))].

Sum over i by subadditivity. The entropy of the two blocks is at least L(1+h(q))-h(delta)-2Ldelta by coupling to the true law. Subtract the conditional entropy bound from this and use I(X,Y;W)<=log_2 D. Take L=floor(log_2(1/epsilon)-2log_2 log_2(1/epsilon)). The gate is charged explicitly, so delta tends to zero.

Near q=1/2, C(q)=|lambda|/ln(2)+O(lambda^2), rather than the quadratic capacity 1-h(q). The fixed-pair entropy bound is attained exactly: given a fair shared sign, report two conditionally independent versions of it with sign mean magnitude sqrt(|lambda|), flipping the convention on one side when lambda<0. This attains the one-pair information cost, not a finite-state generator for the unrestricted fold.
