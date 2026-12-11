# The exact nonlinear Nim exception at two-bit width

The [private-bit rigidity theorem](https://github.com/eliottcassidy2000/math/blob/8eca9420ef481c7de6c638d7e2dd3ff290b1fe74/05-knowledge/results/hadamard_nim_nonlinear_translation_rigidity_all_widths_20261211.md) leaves width two exceptional. The missing subfield premise is the only place the proof changes. At width two and any d≥1 there are exactly 16 translation-equivariant board maps descending to the Nim value: eight affine and eight nonlinear. Exactly four are reversible, and all four reversible maps are affine.

Let K=F₄ in the raw basis (1,ω), with ω²+ω+1=0. The raw one-lane rotation is ρ(x)=ωx², since it exchanges the two basis words. Write R_t(B) for the Nim read after translations t∈F₂^d. Translating every lane gives

    R_(t+1)(B)=F_d(R_t(B)),   F_d(x)=ω^d x².

This follows by conjugating each product of basis words, without making any assumption on the binary tensor B. Note that F_d is an involution: ω^(3d)=1. The half-grid of reads with the last translation bit zero gives a bijective linear observation coordinate system on boards, by the tensor circulant argument. Within it, each of the first d−1 translations just permutes coordinates. Translating the last lane takes the complementary index on all first lanes and applies F_d to the value.

Any descended function E:K→K must act coordinatewise on this observation system, and it commutes with every board translation exactly when E commutes with F_d. This condition is necessary by the all-lane relation and surjectivity of the read. It is sufficient by the displayed description of each translation. Thus there is no extra compatibility test hidden in the tensor.

The involution F_d fixes 0 and c=ω^(−d), and exchanges the other two values. Each fixed input has two choices of output (necessarily fixed). Choosing the output of one nonfixed input in four ways then forces the other output. This gives 2²·4=16 functions. The commuting linear maps are the four matrices αI+β(F_d−I) over F₂, since F_d is a single size-two Jordan block. Translations by either fixed value give eight affine functions. The other eight are nonlinear; for example fix both fixed inputs and send both members of the transposed pair to 0, giving unequal fiber sizes 3 and 1. The four reversible functions are identity, addition of c, F_d, and F_d followed by addition of c. In board coordinates these are precisely identity, global bit complement, simultaneous translation of all lanes, and its composition with complement: the all-ones board reads (1+ω)^d=ω^(−d).

At width one the board is one bit and the trivial translation group leaves all four bit maps. At width two the extra nonlinear maps are all noninvertible; for width at least four and at least two lanes the entire nonlinear exception disappears. These are observational symmetries, not a claim about preserving legal-game edges.

Replay: `03-artifacts/scripts/hadamard_nim_two_bit_width_nonlinear_replay_20261211.js` checks all 256 prospective value functions against every board translation at d=1,2,3.
