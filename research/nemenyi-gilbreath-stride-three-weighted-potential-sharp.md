# Sharp weighted boundary range for the five-read, stride-three parity tests

In the [stride-three parity graph](https://github.com/eliottcassidy2000/abstract-structures/blob/0df843a1bd320bda957980ad9a5a5ce300aa9122/abstract-concepts/gilbreath-rank-stride-cross-slice-conservation.md), five terminal reads have three independent joint conservation laws. Their potentials are the three nonconstant characters of a pair of bits. **Every trajectory of those two bits is realizable on an odd-residue tape.** Thus the sharp weighted boundary range can be read off from the four potential values, not by estimating a range on unobserved states.

## A two-bit register with no trajectory restriction

Use the eight lane signs P_0,…,P_7 modulo common sign and write a single step as a right cyclic shift of labels (old i goes to i+1), with an optional flip at old 0 before the shift. At the three-step sampling times define

    X=P_3 P_7,    Y=P_4 P_0.

These Walsh characters and XY are visible in the five-read bank: in the cyclic F₂ length-eight mask ring they are x³(1+x⁴), x⁴(1+x⁴), and their XOR, all divisible by (1+x)^4. Across one three-step block, the independently switchable entering signs reach coordinates 3,2,1 in that order. The new potential values therefore have

    X_(j+1)=Q_3 Q_7,  where Q_3 is switchable and Q_7=P_4;
    Y_(j+1)=Q_4 Q_0=P_1 P_5;
    Y_(j+2)=Q_1 Q_5,  where Q_1 is switchable and Q_5=P_2.

Thus the first flip sets X one sample ahead, and the last flip sets Y two samples ahead, independently of that X. At the initial sample, X_0=P_3P_7, Y_0=P_4P_0, and Y_1=P_1P_5 can be set independently by assigning disjoint named site pairs. This proves free trajectory realization. The underlying lane transitions can be implemented by an odd-residue tape, since each new color selects the wrapped sign independently.

For any potential h(X,Y), its stride-three increment is a visible test: the same characters of the rotated mask are in the cyclic visible bank, and only the first (marked) flip affects the next potential. The two intervening flips reach 1 and 2, which the potential does not use.

## Weighted sharpness

Take any w_j strictly decreasing to zero with w_0>0. Summation by parts gives

    Σ_(j≥0) w_j (h_j−h_(j+1))
      = w_0 h_0 − Σ_(j≥1) (w_(j−1)−w_j) h_j.

Write H_min and H_max for the smallest and largest of the four potential values. For a fixed initial pair, the lower and upper sharp bounds are w_0(h_0−H_max) and w_0(h_0−H_min), respectively: each is attained by choosing the constant future at the corresponding extreme. This asserts exact extrema, not that every intermediate real number is attained for every weight sequence. Every basic character therefore has the same fixed-sign rule as a two-level potential, with magnitude exactly twice the sum of weight drops at future samples with the opposite bit. For a genuinely multilevel potential, e.g. h=X+Y, neither sign is forced from a middle level: starting at h_0=0, constant futures +2 and −2 yield −2w_0 and +2w_0, and a constant middle future gives zero.

The identities apply to the residues of consecutive primes; sharpness is proved on arbitrary odd-residue tapes and is not a claim that every realizing trajectory occurs on primes.
