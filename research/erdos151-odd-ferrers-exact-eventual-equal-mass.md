# Exact equal masses for every sufficiently large optimal odd Ferrers profile

The [square-root localization](https://github.com/eliottcassidy2000/math/commit/b587a8b9dbb5a48708b3980e6877c690f0eb01e8) and the [equal-mass kink criterion](https://github.com/eliottcassidy2000/math/commit/162d30b3dc5a242bcba67025a82eda0a411262fc) fit with strict room to spare.

For an optimal odd m row profile, d=l-k obeys d/sqrt(m)<=2/sqrt(3)+o(1). The latter criterion gives a strict unique optimum at total mass t=1/2 whenever

    d^2 [pi^2 m^2 + 16(m-1)] < 16 m^2 (m-1).

Its asymptotic permitted constant is 4/pi. Since 2/sqrt(3)=1.154700...<4/pi=1.273239..., there is a fixed gap. For every sufficiently large odd m the optimal sign count must therefore lie inside the strict equal-mass window. Consequently **every maximizing reduced weighted profile has exactly equal total positive and negative masses for all sufficiently large odd m**. This eliminates the real optimization variable, not just asymptotically but exactly. The all-even theorem already did so at every even m.

The remaining problem is now discrete: compare E|Bin(k,p)/k-Bin(l,p)/l| integrated against dp/(2p) for k+l=m and |k-l|<=(2/sqrt(3)+o(1))*sqrt(m), with t fixed exactly at one half. The pointwise comparison fails at m=27,p=2/5, as recorded in the first source. No assertion that the discrete odd comparison is solved.

This is a direct synthesis, not a new proof of the two input inequalities.