# Four fixed probes with two separated confirmations have a sharp horizon jump

In the [single rare-square pulse model](https://github.com/eliottcassidy2000/math/blob/00038d42648cce2bc88a24b32438c0b9e3d8b5b2/research/hadamard-erdos935-separated-rare-square-confirmation-probes.md), require two hits separated by at least δ>0, with four fixed probes on [0,L]. Put s=exp(−δ). The exact optimal rare-event coefficient is

    0                                      if L<δ;
    2s−exp(−L)                             if δ≤L<3δ;
    3s−2s²                                 if L≥3δ and s≤1/2;
    2s+(1−2s)exp(−(L−2δ))                  if L≥3δ and s≥1/2.

The last two agree at s=1/2. At L=3δ the value jumps by s(1−s)². Below that horizon overlapping confirmation windows can already attain the two-window optimum. Above it the schedule uses three windows, either all at the minimum spacing or with all surplus horizon in the middle gap. No statement about all starts or Erdős #935 follows from the pulse calculation.

## Count minimal confirmation windows before optimizing their lengths

For a fixed schedule discard every confirmation interval containing another. The remaining intervals have strictly increasing start and end times. Each is covered by one pulse with coefficient exp(−length), and any intersection of the two events means the pulse covers the full span from the earlier start to the later end.

With two minimal windows, each length is at least δ, and their union coefficient is at most 2s−exp(−L). For δ<L<2δ this is attained by probes at 0,L−δ,δ,L: the minimal windows are [0,δ] and [L−δ,L]. For 2δ≤L, use probes at 0,δ,L−δ,L; any additional confirmation interval either contains one of those two or, in the case where all adjacent gaps reach δ, makes a third minimal window and only improves the coefficient. In the range L<3δ that latter case cannot occur. For L=2δ the two inner probes may coincide; just use three. At L=δ one interval suffices and attains the same formula. A single interval never beats the two-window estimate.

Three minimal intervals with at most four probes force the endpoint pairs to be (1,2),(2,3),(3,4): there must be three distinct left endpoints and three distinct right endpoints. Hence it is possible only at L≥3δ. Write a,b,c for the three consecutive gaps. Inclusion-exclusion cancels the intersection of the first and third against the triple intersection, giving

    exp(−a)+exp(−b)+exp(−c)−exp(−(a+b))−exp(−(b+c)).

For fixed b this decreases as either a or c increases; thus set both to δ. The expression is 2s+(1−2s)exp(−b), with δ≤b≤L−2δ. It is maximized by b=δ if s≤1/2 and by b=L−2δ if s≥1/2. When s≤1/2 that value is at least 2s, so beats the two-window bound. In the other case it exceeds 2s−exp(−L) by (1−s)²exp(−(L−2δ)). Thus the three-window branch always wins whenever it first becomes possible. Evaluating the left limit at 3δ gives the stated jump.

The jump comes from an exact required separation. It is not a discontinuity of the underlying prime count, nor a claim of the same formula for a growing number of probes.
