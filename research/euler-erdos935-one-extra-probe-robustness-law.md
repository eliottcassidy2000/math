# One extra probe gives a closed robustness distribution over optimal cuts

The [sharp near-optimal volume theorem](https://github.com/eliottcassidy2000/math/blob/fa988ce87c1b999c0ad6cae697cd336c03c0a531/research/erdos935-fully-spaced-sharp-near-optimal-volume.md) gives weights 7/30, 8/15, 7/30 in one seven-probe example. This extends exactly to every fully spaced two-hit bank with one probe beyond whole two-probe blocks: k=2m+3, m≥1. In the strict split regime s>1/2 at surplus Z>0, put

    ρ=e^(−Z/m), B=s(1−s), G=s(2s−1),
    A=ρG+B, C=G+(2−ρ)B,
    R=A(G+2B)/(CB)=1+ρ(G+B)^2/(CB).

There are m+1 maximizing cut sets. Under uniform surplus-gap measure conditioned on being ε-optimal, as ε tends to zero, the two endpoint cut sets each have probability 1/[2+(m−1)R]; each of the m−1 internal cut sets has probability R/[2+(m−1)R]. When m=1 there are just the two reflected endpoint sets. The weights distinguish whether the leftover probe is assigned to an outer block or to an internal block. Every internal placement is more robust than either outer placement whenever an internal placement exists.

## Factor the named leakage costs

The [cut-set classification](https://github.com/eliottcassidy2000/math/blob/7327e61fbda28134142f085370784db29ae55038) places m cuts at positions 2i+e_i, i=1,…,m, with e_i a nondecreasing binary word. The all-zero and all-one words are the endpoint placements. Otherwise the word has one jump, giving an internal placement of the extra probe. All supported positions have surplus Z/m, so the near-optimal volume prefactor is common to the m+1 maximizers.

Only the product of off-support margins changes. Each inactive interior gap is next to either one or two chosen cuts. In the first case its margin is V=(1−ρ)B; in the second, W=(1−ρ)(G+2B), by the named-margin formula. The two boundary margins are A when the adjacent interior cut is unchosen and C when it is chosen. An endpoint placement has one boundary margin A and one C, a single V, and m−1 copies of W. An internal placement has two boundary margins C, two copies of V, and m−2 copies of W. Thus the inverse product for an internal placement divided by that for an endpoint placement is AW/(CV)=R. Expanding the difference A(G+2B)−CB gives ρ(G+B)^2, proving the strict bias and the stated probabilities.

At s=3/4, ρ=1/2, m=2 this specializes to R=16/7 and the seven-probe probabilities. As Z/m tends to infinity at fixed s, ρ tends to zero and the robustness weights become uniform. This is a marked two-hit calculation within the fully spaced pulse model, not an unrestricted scheduling or prime-counting theorem.
