# A reliability crossing enters at square-root distance from saturation

Take the [four-block geometry threshold](https://github.com/eliottcassidy2000/math/commit/fcf96523c4fbaeff3021e487ecee9d49885077cf) in the stated marked precision-curve model. For an equal-cut pair with a simple interior crossing s* of the width power sums, set Δ*=2/s*. Label A as the cheaper mask at vanishing error and B as the cheaper mask at saturation just above Δ*. Then as Δ decreases to Δ* from above, the unique crossing obeys
 
    η_cross(Δ) = η_sat,A(Δ) − K sqrt(Δ−Δ*) + O(Δ−Δ*),
    K² = (1/2) F_A,tt(0,Δ*) · ∂_Δ[F_A(0,Δ)−F_B(0,Δ)]_(Δ=*).

Here F_X(t,Δ)=(Δ+t) log₂ Σ_i p_(X,i)^((1+t)/(Δ+t)), η_sat,X=−F_X,t(0,Δ)/2, and p_(X,i) are the squared-width fractions. K is positive. At the crossing, B is already saturated and A is not. This is a local onset law, not a new assertion about crossings outside the model or about absolute shtukas.

## Proof

At (t,Δ)=(0,Δ*) the two objectives coincide. For t>0 near zero the width power increases through s*, so F_A−F_B crosses from positive to negative and its t derivative there is strictly negative. Consequently η_sat,A(Δ*)>η_sat,B(Δ*). The width power at t=0 decreases with Δ, so the saturated-value gap g(Δ)=F_A(0,Δ)−F_B(0,Δ) has g(Δ*)=0 and g′(Δ*)>0. The same signs follow directly by differentiating s=2(1+t)/(Δ+t).

For Δ close to the threshold the unique crossing lies in the interval between the two saturation exponents, near A's saturation. Indeed, at threshold the curves strictly differ below A's saturation: at η<η_sat,B evaluate the A objective at the positive B optimizer, while at η between saturations A strictly improves upon its value at t=0. As Δ rises slightly, A is strictly more expensive at its own saturation, and the strict gap at any nearby fixed distance below it persists. These facts localize the crossing and ensure that B is saturated there.

Write h=η_sat,A(Δ)−η≥0. Around t=0 the objective for A is
 
    F_A(0,Δ) − 2ht + (F_A,tt(0,Δ)/2)t² + O(t³).

The second derivative is strictly positive by the tilted variance of log p_A. Thus its optimizer is t=2h/F_A,tt(0,Δ)+O(h²), and its optimal value is F_A(0,Δ)−2h²/F_A,tt(0,Δ)+O(h³), with uniform errors near Δ*. Equating to B's saturated value gives g(Δ)=2h²/F_A,tt(0,Δ)+O(h³). Since g has a simple zero, this first implies h=Θ(sqrt(Δ−Δ*)); substitution yields the claimed coefficient and the O(Δ−Δ*) error.

## Width-21 illustration

For A=(1,4,6,10), B=(2,2,8,9), the power-sum root is approximately 1.765836399, so Δ*≈1.132607755. At threshold the two saturation exponents are approximately 0.002882984 for A and 0.002591055 for B, and K≈0.004869789. These are illustrative evaluations of the exact derivative formula, not inputs to the proof.
