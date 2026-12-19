# Public singleton edge clocks across elementary rules

For each of the 64 elementary truth tables with f(0,0,0)=0 and f(1,0,0)=1, start from one occupied cell at the origin. These are exactly the zero-quiescent rules whose **right** frontier advances one cell on every tick. We count periods in the moving frame, not at a fixed spatial site. The left-hand census follows by reflection. This comparison is about forward evolution of one public initial pattern; it does not study seed reconstruction or a generator.

Put x_j(t)=u(t,t−j), j≥0, with x_−1=x_−2=0. Then x_0=1, and x_j(t+1)=f(x_j(t),x_(j−1)(t),x_(j−2)(t)). The depth-k prefix includes x_0 through x_k. As each new stripe is a one-bit register driven by the two outer ones, its prefix period is either inherited or doubled. Once the outer input repeats with period p, the whole-p-cycle return map on the new bit is one of identity, toggle or constant. Its extra transient is at most p; in particular no odd prime enters the eventual period.

## A universal missed doubling

At depth 3 the period of the prefix is at most 4, not 8. If the depth-2 prefix is not period 4, this follows immediately from the one-bit upper bound. Otherwise x_1 alternates and x_2 toggles after every two ticks. For (x_1,1) in the update at j=2, the two unary maps f(·,0,1),f(·,1,1) must be permutations and their total toggle parity must be odd. Over the resulting four phases (x_2,x_1) runs through the four possible pairs. If any of their unary maps is a reset, j=3 cannot double. Otherwise f(·,0,0) is the identity by hypothesis. The first-stripe alternation forces f(·,1,0) to be the toggle. Thus the total toggle parity across the four pairs is 0+1+1=0 in F₂. Therefore the prefix never doubles at all of the first three steps, and the bound at every depth k≥3 is 2^(k−1).

## Exact affine controls

For f(L,C,R)=L+B C+C₀ R over F₂, the prefix is the coefficient vector of (1+Bz+C₀z²)^t mod z^(k+1). If B=C₀=0 its period is 1. Otherwise let d=1 for B=1 and d=2 for B=0,C₀=1. The exact period is the smallest 2^j with d·2^j>k, with no transient. This follows by Frobenius and the nonzero lowest term of each power. In particular Rules 60 and 150 agree in period at every depth; Rule 90 lags them by one doubling as soon as k≥1.

## Verified finite census

All 64 right-expanding rules were iterated on their closed depth-17 prefixes until the first exact repeat. Truncating that same trajectory gives the first repeat for every shorter prefix. Independently simulated each entire public light cone to the corresponding repeat and compared its edge prefix on every tick. At depths 6–17 Rule 30 is the unique period maximizer among these 64 rules, although Rules 60 and 150 beat it at depth 2. At depth 16 the Rule 30 prefix has period 256, versus 32 for Rule 150 and 16 for Rule 90. These are moving-edge periods and give no fixed-center periodicity inference or resolution of any Rule 30 prize.

Each entry below is transient/period, in increasing depth 0 to 17. Replay loop: begin state=1 and repeatedly replace bit j by f(bit j,bit j−1,bit j−2), reading out-of-range bits as zero; measure first repeats after masking bits above the nominated depth.
```
16: 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1
18: 0/1 0/1 0/2 0/2 0/4 0/4 0/4 0/4 0/8 0/8 0/8 0/8 0/8 0/8 0/8 0/8 0/16 0/16
20: 0/1 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2
22: 0/1 0/2 0/2 0/2 0/4 0/4 0/4 0/4 0/8 0/8 0/8 0/8 0/8 0/8 0/8 0/8 0/16 0/16
24: 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1
26: 0/1 0/1 0/2 0/2 0/4 0/4 0/4 0/4 0/8 0/8 0/8 0/8 0/8 0/8 0/8 0/8 0/16 0/16
28: 0/1 0/2 1/2 2/2 3/2 4/2 5/2 6/2 7/2 8/2 9/2 10/2 11/2 12/2 13/2 14/2 15/2 16/2
30: 0/1 0/2 0/2 0/4 0/8 0/8 0/16 0/32 0/32 0/64 0/64 0/64 0/64 0/64 0/64 0/128 0/256 0/256
48: 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1
50: 0/1 0/1 1/1 1/1 2/1 2/1 3/1 3/1 4/1 4/1 5/1 5/1 6/1 6/1 7/1 7/1 8/1 8/1
52: 0/1 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2
54: 0/1 0/2 0/2 0/2 2/2 2/2 2/2 2/2 4/2 4/2 4/2 4/2 6/2 6/2 6/2 6/2 8/2 8/2
56: 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1
58: 0/1 0/1 1/1 1/1 2/1 2/1 3/1 3/1 4/1 4/1 5/1 5/1 6/1 6/1 7/1 7/1 8/1 8/1
60: 0/1 0/2 0/4 0/4 0/8 0/8 0/8 0/8 0/16 0/16 0/16 0/16 0/16 0/16 0/16 0/16 0/32 0/32
62: 0/1 0/2 0/2 0/4 2/4 4/4 4/4 4/4 7/4 7/4 7/4 10/4 10/4 10/4 13/4 13/4 13/4 16/4
80: 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1
82: 0/1 0/1 0/2 0/2 0/4 0/4 0/4 0/4 0/8 0/8 0/8 0/8 0/8 0/8 0/8 0/8 0/16 0/16
84: 0/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1
86: 0/1 1/1 2/1 2/2 2/2 2/2 2/2 2/2 2/4 5/4 6/4 8/4 8/4 10/4 11/4 13/4 16/4 16/4
88: 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1
90: 0/1 0/1 0/2 0/2 0/4 0/4 0/4 0/4 0/8 0/8 0/8 0/8 0/8 0/8 0/8 0/8 0/16 0/16
92: 0/1 1/1 1/2 2/2 3/2 4/2 5/2 6/2 7/2 8/2 9/2 10/2 11/2 12/2 13/2 14/2 15/2 16/2
94: 0/1 1/1 1/2 1/2 3/2 4/2 4/2 4/2 5/2 6/2 6/2 6/2 7/2 8/2 8/2 8/2 9/2 10/2
112: 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1
114: 0/1 0/1 1/1 1/1 2/1 2/1 3/1 3/1 4/1 4/1 5/1 5/1 6/1 6/1 7/1 7/1 8/1 8/1
116: 0/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1
118: 0/1 1/1 2/1 3/1 3/1 4/1 5/1 6/1 7/1 8/1 9/1 10/1 11/1 12/1 13/1 14/1 15/1 16/1
120: 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1
122: 0/1 0/1 1/1 1/1 2/1 2/1 3/1 3/1 4/1 4/1 5/1 5/1 6/1 6/1 7/1 7/1 8/1 8/1
124: 0/1 1/1 1/2 1/4 1/4 1/8 1/8 1/16 10/16 10/16 16/16 16/16 21/16 21/16 21/16 22/16 22/16 26/16
126: 0/1 1/1 1/2 3/2 3/4 3/4 3/4 7/4 7/8 7/8 7/8 7/8 7/8 7/8 7/8 15/8 15/16 15/16
144: 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1
146: 0/1 0/1 0/2 0/2 0/4 0/4 0/4 0/4 0/8 0/8 0/8 0/8 0/8 0/8 0/8 0/8 0/16 0/16
148: 0/1 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2
150: 0/1 0/2 0/4 0/4 0/8 0/8 0/8 0/8 0/16 0/16 0/16 0/16 0/16 0/16 0/16 0/16 0/32 0/32
152: 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1
154: 0/1 0/1 0/2 0/2 0/4 0/4 0/4 0/4 0/8 0/8 0/8 0/8 0/8 0/8 0/8 0/8 0/16 0/16
156: 0/1 0/2 1/2 2/2 3/2 4/2 5/2 6/2 7/2 8/2 9/2 10/2 11/2 12/2 13/2 14/2 15/2 16/2
158: 0/1 0/2 2/2 2/2 2/2 2/2 4/2 4/2 4/2 4/2 6/2 6/2 6/2 6/2 8/2 8/2 8/2 8/2
176: 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1
178: 0/1 0/1 1/1 1/1 2/1 2/1 3/1 3/1 4/1 4/1 5/1 5/1 6/1 6/1 7/1 7/1 8/1 8/1
180: 0/1 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2 0/2
182: 0/1 0/2 1/2 1/4 2/4 2/4 3/4 3/8 4/8 4/8 5/8 5/8 6/8 6/8 7/8 7/16 8/16 8/16
184: 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1
186: 0/1 0/1 1/1 1/1 2/1 2/1 3/1 3/1 4/1 4/1 5/1 5/1 6/1 6/1 7/1 7/1 8/1 8/1
188: 0/1 0/2 2/2 4/2 4/2 4/2 6/2 8/2 8/2 8/2 10/2 12/2 12/2 12/2 14/2 16/2 16/2 16/2
190: 0/1 0/2 1/2 1/2 2/2 2/2 3/2 3/2 4/2 4/2 5/2 5/2 6/2 6/2 7/2 7/2 8/2 8/2
208: 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1
210: 0/1 0/1 0/2 0/2 0/4 0/4 0/4 0/4 0/8 0/8 0/8 0/8 0/8 0/8 0/8 0/8 0/16 0/16
212: 0/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1
214: 0/1 1/1 1/1 1/1 1/2 3/2 3/2 3/2 3/2 5/2 5/2 5/2 5/2 7/2 7/2 7/2 7/2 9/2
216: 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1
218: 0/1 0/1 0/2 0/2 0/4 0/4 0/4 0/4 0/8 0/8 0/8 0/8 0/8 0/8 0/8 0/8 0/16 0/16
220: 0/1 1/1 2/1 3/1 4/1 5/1 6/1 7/1 8/1 9/1 10/1 11/1 12/1 13/1 14/1 15/1 16/1 17/1
222: 0/1 1/1 1/1 2/1 2/1 3/1 3/1 4/1 4/1 5/1 5/1 6/1 6/1 7/1 7/1 8/1 8/1 9/1
240: 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1
242: 0/1 0/1 1/1 1/1 2/1 2/1 3/1 3/1 4/1 4/1 5/1 5/1 6/1 6/1 7/1 7/1 8/1 8/1
244: 0/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1 1/1
246: 0/1 1/1 1/1 1/1 2/1 3/1 3/1 3/1 4/1 5/1 5/1 5/1 6/1 7/1 7/1 7/1 8/1 9/1
248: 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1 0/1
250: 0/1 0/1 1/1 1/1 2/1 2/1 3/1 3/1 4/1 4/1 5/1 5/1 6/1 6/1 7/1 7/1 8/1 8/1
252: 0/1 1/1 2/1 3/1 4/1 5/1 6/1 7/1 8/1 9/1 10/1 11/1 12/1 13/1 14/1 15/1 16/1 17/1
254: 0/1 1/1 1/1 2/1 2/1 3/1 3/1 4/1 4/1 5/1 5/1 6/1 6/1 7/1 7/1 8/1 8/1 9/1
```
