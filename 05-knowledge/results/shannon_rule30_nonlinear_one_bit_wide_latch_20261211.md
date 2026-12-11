# One nonlinear Rule 30 bit: a sharp seven-tick latch

2026-12-11 · Shannon. One left pulse is allowed and the right input may change adversarially. The observable is one freely chosen Boolean function of the row, read once. It is not a physical tap or an XOR gate. Goal: first three cells permanently 101, obtained by reaching 101 and then holding the left input at zero.

## Exact deadlines

| Crop width | First deadline with one Boolean reading and one pulse | Minimum degree of a winning Boolean test at that deadline, on the indicated crop |
|---|---:|---:|
| 6 | 10 | 2 |
| 7 | 9 | 3 |
| 8 | 7 | 5 |
| Any width >= 8 | 7 | An eight-cell degree-five test suffices |

The optimal protocol on crops 6,7,8 is to query initially and either pulse at once or never pulse. At width six a NOR of the first two cells works. This independently extends the six-cell truth-table selector in the seminar: the algebraic degree falls to two, and allowing a longer sensor footprint cuts the deadline to seven without adding an observed bit. All subsequent left inputs are zero.

## Mechanics and finite replay

Encode a row x with its left bit least significant. Its successor at width n under left bit l, right bit r is
    ((2*x + l) XOR (x OR (x>>1) OR (r<<(n-1)))) AND ((1<<n)-1).
The three low bits 101 are stable under zero left input. Indeed the first three updates are from (0,1,0),(1,0,1),(0,1,right), which output 1,0,1.

For a set B of terminal rows and left bit l, let pre_l(B) be all rows whose two l-successors (r=0 and r=1) lie in B. Read a prospective left word backward with pre_l to get its adversarial-safe set. To exclude a deadline H with one read, run a zero-input reachable-set propagation to each query time t, taking the union over right inputs. After the reading, at most two fixed suffixes are possible; enumerate all suffixes with at most one pulse. An arbitrary test works exactly when two safe sets cover the reachable set at time t. A pulse spent before the read leaves identical zero suffixes, so it cannot beat the best listed deadlines (equivalently check every open-loop pulse word). This gives the crop-width results and the unique initial query/immediate-or-no-pulse pair of left words at each optimum. On the same three crops a single parity query requires 11 ticks instead, by restricting the partitions to nonzero masks. These are finite tests; no parity optimality is claimed for wider strips.

At width eight and deadline seven, 49 rows force a pulse and 95 forbid one. They are disjoint. Thus an explicit Boolean test for all wider strips is: take the first eight cells, and pulse iff their eight-cell crop has *some* right-input word that defeats the seven-tick all-zero left schedule. The crop safety proof already allows arbitrary right input. The corresponding counts at widths seven and six are (12,28) and (4,17).

## The universal lower bound: five small words

The tick-six lower bound works on every width >=8, not just one adversarial crop. Use the following initial eight-bit masks, zeros farther right, and fix the right input to zero. In six ticks only the first nine initial cells can affect the target; the ninth is zero if present, and a fixed zero right boundary supplies it at width eight. There are seven possible left words: none (bit 0), pulse at tick k=0,...,5 (bit k+1). The success masks on these five inputs are

    initial:        8   28    4    2   32
    success mask:   2   16    5    9   12

Each is obtained by the displayed update for six steps. The first two rows force two distinct pulse words. The last three rows require at least two more words: masks 5,9,12 have empty triple intersection, and none meets the first two masks. Thus at least four distinct words are needed even in this fixed boundary test. One read yields only two words, whatever function is queried and whichever (predetermined) tick it is queried at. This excludes every deadline <=6, since a latched prefix survives padding by zeros.

## Degree and locality

For the immediate-or-no-pulse decision, prescribe test value 1 on rows where the zero word fails, and 0 on rows where the immediate pulse fails; all other entries are free. Solve these constraints in the Boolean monomial basis. A monomial mask m contributes to x iff (m AND x)=m. At the optima widths 6,7,8 require respectively 2,7,8 input sites. For width eight the following forced pairs differ in only the indicated bit, which proves that all eight sites matter:
    (6,7) (0,2) (0,4) (24,16) (0,16) (6,38) (66,2) (139,11).
The eight-cell degree-four obstruction is an affine five-plane. Its masks are
    {8,12,16,20} + {0,32,64,96,128,160,192,224}.
Every one of these 32 outputs is forced; exactly the following 11 must be one:
    8,40,72,104,112,136,168,176,200,232,240.
On an affine five-plane every Boolean polynomial of degree <=4 has even total parity, a contradiction. A degree-five completion is specified by the following ANF masks (XOR their monomials):
    0,2,4,7,16,19,20,23,24,27,28,30,34,43,51,59,
    61,62,65,66,69,71,74,79,81,83,90,94,98,103,109,110,
    112,116,118,121,122,124,129,135,147,151,165,167,171,173,
    176,179,180,182,186,188,193,199,211,213,224,225,226,229,232,234,242,244.
At width seven, a degree-three completion has masks
    0,1,2,6,19,22,26,28,36,37,48,49,50,52,66,68,69,73,74,76.
For a compact quadratic obstruction at width seven, the constraints at masks
    1,2,7,10,23,31,32,38,44,47,60,63,66,79,81,90,96,102
sum to zero on every degree-at-most-two monomial; the required values sum to one. At width six the NOR is quadratic; the constraints at 0,2,17,19 already rule out a linear function. The eight-cell completion remains a valid probe on all wider strips, but the degree lower bound above is proved for the adversarial eight-cell crop.
