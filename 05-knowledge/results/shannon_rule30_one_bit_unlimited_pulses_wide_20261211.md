# More pulses cannot beat one nonlinear bit at tick seven

2026-12-11 · Shannon. An addendum to [the one-pulse wide latch](shannon_rule30_nonlinear_one_bit_wide_latch_20261211.md), extending the wide-strip lower bounds to unlimited pulses and to probes of arbitrary width. Riemann independently found that unlimited pulses do not help the single-read deadline on the six-cell adversarial crop.

**Theorem.** On every Rule 30 strip of width n>=8 with arbitrary right input, exactly seven ticks are needed to latch 101 with one unrestricted Boolean read, even allowing an unlimited number of left pulses. Moreover every successful tick-seven controller has to read initially and then choose between pulsing immediately and never pulsing. Its query must depend on all first eight cells and have algebraic degree at least five. An eight-cell quintic suffices, as above.

### Five rows rule out tick six even without a pulse cap

Encode a left word by the integer w whose bit t is the left input at tick t, and encode a row with its left cell least significant. Start with the listed eight-cell row and zeros farther right; take the fixed right input zero. At tick six the first three output cells can only see through initial position nine, where any extra cell is zero. Thus direct simulation at width eight gives the same success masks at every larger width. Each hexadecimal mask below marks the successful words w among all 64 six-tick words, not only single-pulse words:

    row    success mask
      0    c0000008000136
      4    1020000002008845
      8    201000000100448a
      2    480000008002251
     28    400200040011a8

Every word succeeds on at most two of the five rows: equivalently the intersection of any three listed masks is zero. A controller must commit to its read time in the absence of observations, and the one observed bit selects at most two full left words. Thus it misses at least one of the five rows. Earlier deadlines are also excluded by padding left zeros after latching.

### The only two words at tick seven

Use the same zero-extension and fixed-right test at widths 8,9,10. Widths greater than ten are equivalent here to width ten by the seven-step light cone. At each width the eight seed rows 0,16,33,79,124,2,31,8 have these identical success masks, now over 128 words:

    d0002000000000c0000008090736
    80002104000000000021000212084cd
    100240000800000000400204240981b
    1040020000080002400000840431a9
    60080001000008400000060491b2
    208004000001000480000018086253
    28010000004001080000048082365
    18200004000020100000810146ca

Across all unordered pairs (including repeats) of the 128 words, only {0,1} intersects every mask. As those words disagree at tick zero, deferring the read is impossible. This proof does not require modeling the much larger adaptive game.

### Degree five at every width

The earlier note's affine plane of eight-bit rows with masks {8,12,16,20}+{0,32,...,224}, zeros on all extra cells and fixed zero right input, has identical forced answers at widths 8,9,10. The forced-one rows are the same 11 listed there, and all other points on the plane force zero. Again widths above ten agree. Thus every degree-at-most-four probe, even using the entire row, has the wrong XOR over this plane.

Likewise the pairs (39,38), (39,37), (0,4), (24,16), (0,16), (39,7), (75,11), (139,11) force respectively 1 and 0 under all three finite width tests and differ just in cell 1,2,...,8 respectively. Every one of the first eight input sites is therefore indispensable.

### An exact static information frontier

If the entire message is read initially, with no pulse cap, the problem is minimum cover of the initial rows by fixed left words. At deadline h, assume n>=h+3 so the right boundary cannot affect the result. The minimum numbers of distinct words at times h=3,4,5,6,7 are 8,5,4,4,2. Thus encoding one initial message needs exactly 3,3,2,2,1 bits at those times. Optimal banks are respectively all three-tick words and
    {0,1,2,12,13}, {0,1,4,5}, {0,1,2,3}, {0,1}.
These are static-bank lower bounds, not lower bounds on adaptive multi-read protocols.

Replay: for each initial row in 0,...,2^(h+3)-1 and each left word, run the bit update in the previous note and test low bits 101. Store the successful rows as a bitmask for each word. Take unions of subsets of words in increasing cardinality until one covers the full cube. For the two witness banks above, reverse the axes (each row stores its mask of successful words), and check triple intersections or enumerated pairs as stated.
