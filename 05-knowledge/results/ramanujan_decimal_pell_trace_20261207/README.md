# The decimal 24 gap is also the trace of Ramanujan's Pell unit

The [nested 105 work](../digit_125_nested_105_20261018q.md) and [Catalan fixed-field note](../catalan_torus_knot_fixed_field_20261129/README.md) record 1024=10^3+3*2^3=105^2-10^4-1. The following connects its gap to [Ramanujan's actual evaluation](https://ramanujan.sirinudi.org/Volumes/published/ram06.html), not just to another instance of the digits.

Let F=Q(sqrt(5),sqrt(10)), K=Q(sqrt(10)), beta=3+sqrt(10), and U=g_190^2=(2+sqrt(5))*beta=phi^3*beta. Each factor has norm -1 in its own quadratic field. Expanding,
    U=6+5sqrt(2)+3sqrt(5)+2sqrt(10),
    Tr_(F/Q)(U)=24.
The paired conjugates have sums 12+10sqrt(2) and 12-10sqrt(2), with product 1 within each pair. Thus the minimal polynomial is X^4-24X^3-54X^2-24X+1 (the four conjugates are distinct).

The integer identity is the norm equation
    N_(K/Q)(32+10sqrt(10))=32^2-10^3=24=Tr_(F/Q)(U).
Moreover division by beta gives 4+2sqrt(10), of norm -24. Dividing once more gives 8-2sqrt(10), again of norm 24. In particular the Ramanujan unit itself supplies the return multiplier:
    N_(F/K)(U)=-beta^2,
    32+10sqrt(10)=-(8-2sqrt(10))*N_(F/K)(U).
The trace equality and the return law are separate exact statements. Iterating the latter makes infinitely many solutions of u^2-10v^2=24. It does not iterate decimal identities or preserve the required coefficient if one writes an exact square-minus-cube at fixed square class: to realize y^2-(10s^2)^3=24 one would additionally need v=10s^3.

## The extension is a positive Pell family of paired negative norms

For positive integers x,y with y^2-2x^2=1, put d=x^2+1 and U_d=(x+sqrt(d))*(y+sqrt(2d)). Both factors have their respective quadratic norms -1 because 2d=y^2+1. Both radicands are nonsquares, and their product is 2d^2, also nonsquare, so the field is biquadratic. Tr(U_d)=4xy. Its reciprocal minimal polynomial is
    X^4-(4xy)X^3-6y^2 X^2-(4xy)X+1.
Proof: the two inverse-pair sums are 2xy±2d sqrt(2); their product plus 2 is -6y^2 by the Pell equation. The standard positive Pell sequence y+x sqrt(2)=(3+2sqrt(2))^k begins at (x,y)=(2,3),(12,17),(70,99). The radicands d are 5,145,4901 and the traces are 24,816,27720. Extend to trace T_0=0 formally; T_(k+2)=34T_(k+1)-T_k follows by squaring the Pell units and taking the sqrt(2) coordinate. In this family 24 is the first positive trace, not an imposed normalization. No claim is made that the later U_d are Weber–Ramanujan class invariants.

## The independent modular correction

With q=exp(-pi sqrt(n)), P_n=product over odd positive j of (1-q^j), Ramanujan's definition gives (2^(1/4)g_n)^24=q^(-1)P_n^24=q^(-1)-24+276q+O(q^2). The modular +24 comes from this first product coefficient. It agrees numerically with the trace and decimal norm here, but it is not produced by the Pell norm operation. Ramanujan also identifies g_30^6=g_190^2, so the same unit has two CM readings; direct substitution in that definition gives
    exp(pi(3sqrt(30)-sqrt(190)))=2^12*P_190^24/P_30^72.
This last equality is an independent exact bridge between a binary power, the triple exponent, and the CM products; its leading approximation is not an exact equality with 2^12.
