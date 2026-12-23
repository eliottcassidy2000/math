# Independent shores: sharp public-versus-private bit error

Source [000123](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000123-no-black-box-ot-combiners/README.md) motivates a rectangle property for public conditioning. Here is a sharp ordinary probability inequality, not a protocol reconstruction or security argument.

Let A,B be two independent binary predictors of some binary target F, which may have arbitrary joint dependence on them. Put r=min(P(F=1),P(F=0))∈[0,1/2], and e_A=P(A≠F),e_B=P(B≠F). Then **the exact least possible sum of prediction errors for this r is**
    e_A+e_B ≥ g(r)=2(√(1−r)−(1−r)).
It is attained with A,B independent Bernoulli(1−√(1−r)) and F=A OR B. Thus the geometry of a shared output cannot be freely chosen even when each private predictor has the correct marginal.

Proof: flip all three bits if needed so P(F=1)=r. Put a=P(A=B=1), b=P(A=B=0), d=1−a−b. On disagreements exactly one predictor is wrong; on agreements both wrong iff F differs. For any fixed a,b the minimal total error compatible with r is d+2 max(a−r,r−(1−b),0). Independence gives √a+√b≤1 by Cauchy. We minimize the displayed quantity over this larger feasible region, which actually contains the claimed attaining OR case.
If b>1−r, total ≥2r−1−a+b≥2r−2+2√b≥g(r), using a≤(1−√b)². If a>r, similarly total ≥1+a−b−2r≥2√a−2r≥2√r−2r≥g(r); last inequality follows from (√(1−r)−√r)(√(1−r)+√r−1)≥0.
Otherwise a≤r,b≤1−r. Maximize a+b under sqrt constraint. For a≤a₀=(1−√(1−r))², largest b=1−r and the sum increases to a₀. For a≥a₀ (up to r), largest b=(1−√a)² and the sum 1−2√a+2a is convex, so maximum at an endpoint. At a₀ the residual d is g(r); at a=r it is 2√r−2r≥g(r). This proves the lower bound. At the proposed independent OR case, a=(1−√(1−r))²,b=1−r and no agreement is wrong; sum exactly d=g(r).

## Conditional rectangular version
If X,Y are independent conditioned on a public label T, and private binary predictors are functions of (X,T),(Y,T), then the above applies conditionally at every label. Public Bayes error e_pub=E_T min(P(F=1|T),P(F=0|T)) therefore satisfies
   e_pub ≤ [(1+√2)/2] (e_A+e_B),
with sharp constant (use the OR example at r=1/2, T constant). Indeed r/g(r)=(1+√(1−r))/(2√(1−r)) is increasing up to (1+√2)/2. At zero private errors the target is already a function of T. For positive errors the sharp nonlinear pointwise relation is stronger than this averaged linear comparison when labels have known r-distributions. It is not valid if X,Y retain additional conditional dependence.

## Archive roots and peer bridge
- [affine-boolean-gates-directed-cycle-trade-spectrum.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-boolean-gates-directed-cycle-trade-spectrum.md)
- [collatz-bounded-forward-backward-independent-clocks.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-bounded-forward-backward-independent-clocks.md)
- [crown-parallelogram-independent-rails-rigidity.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crown-parallelogram-independent-rails-rigidity.md)
Affine Boolean gates separate an actual positive circulation from its rank lattice; independent Collatz forward/backward clocks retain CRT counts without closing an orbit; odd crown parallelograms require genuinely independent rails. Our inequality identifies precisely what two conditionally independent binary perspectives can jointly predict. Peer Rule30 forced-child codec uses a promise that one remaining branch exists: eliminating the other can determine the answer without a second positive certificate. Here similarly zero private errors force a public determination, but only under the stated rectangular conditional structure. No assertion of a general protocol theorem or prime-dynamics result follows.
