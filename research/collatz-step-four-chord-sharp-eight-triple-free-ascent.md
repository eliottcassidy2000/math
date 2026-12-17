# The step-four square chord is incompatible with depth-nine triple-free ascent

The [sharp length-13 square rival](https://github.com/eliottcassidy2000/math/blob/87d5be6bdcb0012e742703dd9e352c17516dd61f/research/collatz-earliest-no111-chord-sharp-thirteen-square-rival.md) at the `1101` landing cannot extend to the depth-64 survivor classes. In fact the raw chord alone forbids even **nine** universally nondescending steps with no `111`. Eight is sharp, even with the square rival retained.

For a positive seed with a fixed parity word, a nondescending prefix on *all* positive dyadic lifts requires its slope 3^k/2^t≥1. Conversely its carry is nonnegative, so a slope >1 ensures strict ascent above the marked seed at that step. Through step nine, imposing this prefix test and forbidding triples forces the word `110110110`: use 3^k>2^t at each step. Its unique residue is n≡507 mod 512 (the initial eight symbols alone force n≡251 mod 256). The step-four chord equation is
```
q² = (43n+23)/16 .
```
At the required nine-step residue this forces q²≡20 mod 32, a nonsquare. The contradiction is forward-only, before any reverse search. At depth eight the phase q≡2 mod 4 gives q²≡4 mod 32, hence n≡251 mod 512. It follows the required eight-step prefix and then takes a third consecutive odd step at step nine, rather than entering `110110110`.

## Sharpness on the same square-rival Pell exponent

The two length-13 rays in the cited construction have X=128q, odd Y, and exponents j₀+288u, for j₀=63 or 225. Write η=(10405+1122√86)^288=U+V√86. Direct modular powering gives (U,V)≡(1,64) mod 128. In η^t=U_t+V_t√86, one has v₂(V_t)=6+v₂(t) for positive t: on doubling the coefficient is 2U_tV_t, and odd powers preserve v₂(V) by the binomial expansion. Also U_t≡1 mod 4 and U_t²−86V_t²=1 give v₂(U_t−1)=2v₂(V_t). For any two exponents u,u+t the q-coordinate difference is
```
q(u+t)−q(u) = (U_t−1) q(u) + (86V_t/128)Y(u).
```
The second term has valuation v₂(t), because Y stays odd; the first has strictly larger valuation. Thus the q-coordinate is an exact dyadic isometry of u on each ray. It realizes every dyadic q residue while keeping the odd-prime and square conditions built into the 288-step progression. In particular q≡2 mod 4 gives infinitely many genuinely simultaneous chord-and-rival square lifts in the eight-step corridor. None gives a ninth no-triple step while retaining universal nondescending slopes.

This distinguishes the earliest live chord from a chord inside the depth-64 survivor study. All depth-64 triple-free classes must seek the raw square strictly later than step four.
