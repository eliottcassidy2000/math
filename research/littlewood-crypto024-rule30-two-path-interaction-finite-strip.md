# 024: Exact Rule30 two-path interaction staircase

Scope: [000024-eitherkem-decoding-or-lwe](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000024-eitherkem-decoding-or-lwe) is cryptographic research; manifest only inspected. This session advances the independent Rule30 study of [023](https://github.com/eliottcassidy2000/math/commit/630ff237da830980c3e9fd177d4d5613fc95e860), not any decoding or encryption problem.

Let J_t(i) be the indicator that the extreme right initial bit influences x_i(t) under Rule30 with independent fair initial data. We proved Pr(J_t(i)=1)=2^-t; its certificate is a string of t zero center states on a moving diagonal. Now fix two target sites separated by d>=1. We obtain the exact joint law through a finite strip transfer (for any d), and closed formulas for the first even separations:
* d odd: independence, so joint opening probability 2^-2t, at every depth.
* d=2: independence at every depth, joint 2^-2t, despite overlapping left pivots.
* d=4: t=1 independent; for every t>=2, joint probability t*2^(-2t-1), i.e. t/2 times the independent control.
* d=6: independence through t=3, then joint probability (3/4)2^-2t for every t>=4.

Thus the first even separation interactions have opposite signs: four sites overrepresent simultaneous transmission, six sites suppress it. This is exact at arbitrary depth, not a regression from simulated trajectories.

## Moving strip and transfer proof

Write y_s(j)=x_(i+t-1-s+j)(s). The co-moving evolution is
y_(s+1)(j)=y_s(j-2) XOR (y_s(j-1) OR y_s(j)).
The two certificates require y_s(0)=y_s(d)=0 for s=0,...,t-1. For odd d the two collections' fresh leftmost raw indices are i+t-1-2s and i+t-1+d-2s, all distinct; sort them by decreasing index and use left permutivity to get mutual fair independence.

For even d>=2 (indeed any d>=2), fix y_s(0)=0 at all t times. The raw pivot bits for these states, for u_s=y_s(1) at s=0,...,t-2, and for initial y_0(2),...,y_0(d), are all distinct. Sorted triangular dependence proves all these named states are jointly independent fair bits. Consequently conditional on the first certificate, the controlling u_s and initial strip right variables are uniformly independent. Keep d-th position zero at each time. The interior strip state consists of y_s(2),...,y_s(d-1), i.e. d-2 bits. Given this state and u_s, compute j=2..d by the displayed local update using boundary y_s(0)=y_s(d)=0. Reject transitions with new y_(s+1)(d)!=0. The remaining d-2 bits define the next state. Let M_d be the integer transition matrix counting the two possible u choices. Initial strip interiors all possible and initial y_0(d) is required zero. Put N_d(t)=1^T M_d^(t-1) 1. The exact joint opening probability is
2^(-2t-d+2) N_d(t).
This is a finite-state recurrence valid at every depth. The initial count is N_d(1)=2^(d-2). At odd separations the independent-pivot proof gives the same constant N_d(t) for every t.

At d=2 there is no interior variable; new endpoint is u_s, so precisely one choice of u is allowed each time. At d=4, requiring new endpoint zero forces y_s(2)=y_s(3) at times s<t-1. Let this value be z_s. For s<t-2 the next equality forces u_s z_s=0: the two interior updates are u_s OR z_s and u_s XOR z_s. Thus z is nondecreasing, and once it becomes1 subsequent constrained u are zero. The sequence z0,u0,...,u_(t-3) has at most one 1, exactly t possibilities; last u_(t-2) is free. This gives N_4(t)=2t for t>=2, and N_4(1)=4. For d=6 the exact 16-state transfer gives N=16,16,16,12,12,...; the entire state-count vector at t=4 equals its next update, proving the plateau forever. In ascending interior mask order (bit0 is y(2)) that vector is
[1,1,0,2,0,1,0,1,0,2,0,2,1,0,0,1].
Its entries sum to12 and direct update confirms it is fixed. At d=8 the first 14 counts are 64,64,64,64,88,128,168,232,312,416,560,744,992,1320; no extrapolated closed form claimed. Exact finite checking of raw light cones through t=7 confirms the transfer counts.

Three archive roots: [November ribbon transfer](https://github.com/eliottcassidy2000/math/commit/c586c91b31c78abf6579276a2dc11136c2e7c40f), [right-edge certificate pairs](https://github.com/eliottcassidy2000/math/commit/d401470cfd28ea000880b7d58dd5846ef1b191c9), [moving Rule90/150 rim](https://github.com/eliottcassidy2000/math/commit/3ceb68bf8435e2beb932f9b74f89ddf4bcee8d57). Peer moving-right periodic census c28727d80312faf49cb1c9a0cfe48c352eb9b7e5 similarly proves all-depth results through finite state vectors. These are extreme-right influence events, not stationary center-column normality or a solution to a Rule30 prize.
