# Directed Ferrers transport tariff for balanced synchronous Collatz joins

Builds on Fermat's correlated two-rank exclusion, Parmenides's directed support bound, and [Erdős's exact depth-22 first-drop fiber census](https://github.com/eliottcassidy2000/math/blob/72f98eae70fb6f1900d36f8b298d065825d3585e/research/erdos-collatz-critical-first-drop-ternary-collision-first-22-and-persistent-lift.md). This is a restricted join theorem, not universal descent.

## All-depth transport distance

Let two distinct shortcut parity words of equal length L and weight h have one positions p_r,q_r (r=1..h). Let M=3^h, C(p)=sum_r 3^(h-r)2^p_r. Assume both words are multiplier-ballotted at every prefix before their last step (including the times just before each odd letter). Put alpha=log_2(3). Then p_r,q_r <= floor(alpha(r-1)). Both begin 11 when h>=2. This includes the critical first-drop words (L=ceil(alpha h)) and both-arm ascent words (L<=floor(alpha h)).

If their positive starts meet at the same numerical endpoint after L steps, reorder so C(p)>C(q) and put m=C(p)/M-C(q)/M, the positive integer starting gap. Necessarily 4|m since the first two source parity bits are shared.

The directed Ferrers distance D_+=sum max(p_r-q_r,0) and total adjacent-swap distance D=sum |p_r-q_r| obey
    D >= D_+ >= 6m+1.
Indeed each positive rank contributes strictly less than M/3 * (1-2^(-s_r)), s_r=p_r-q_r>0 (r>=2, strict by irrationality). Since 1-2^(-s)<=s/2, the sum of positive contributions is strictly less than M D_+/6, whereas the net difference equals mM. The same estimate without the distance weight gives at least 3m+1 positively moved ranks, consistent with Parmenides. Gap four therefore needs at least 25 directed adjacent swaps, not merely 13 moved ranks.

At D=6m+1, all movements must be forward (any backwards swap consumes a step and would force D_+<=6m). The last changed odd rank must move an even number of slots, because otherwise its term has strictly smaller 3-valuation than every earlier changed term. A positive shift of 2 loses 1/4 relative to the s/2 budget; a second shift of 2 or a shift >=3 loses at least another 1/4. Since net mM requires sum(1-2^-s)>3m, equality distance can only have ONE shift of 2 and 6m-1 shifts of 1. The last changed rank is the two-shift and its immediately preceding rank must also change (otherwise the unique lowest nonzero 3-adic term cannot cancel). Thus at the smallest possible distance 25 for gap four, 24 ranks must move; h>=26 because the first two are fixed. These are necessary conditions, not construction of a distance-25 example.

## Physical no-drop version (not assuming multiplier ballot)

Suppose both actual + rail starts remain at or above their own starts at every prefix before each odd letter, and min start X>1. Before the rth odd of one path from x, define A_(r-1)=sum_{j<r}2^p_j/3^j. Since 2^p_r times the current value is 3^(r-1)(x+A_(r-1)), the no-drop condition gives
    2^p_r <= 3^(r-1)(1+A_(r-1)/x).
Induction yields A_r+x <= x(1+1/(3x))^r. Consequently each positive rank contribution is at most M/3*(1+1/(3X))^(h-1)*(1-2^-s).

If D_+<=6m, and the latest changed rank moves in the positive direction, its even shift causes the 1/4 loss. If instead it moves negatively, the directed bound without that loss is insufficient, but for TOTAL D<=6m the negative shift consumes at least two steps, which gives an even stronger loss. In either case D<=6m implies sum of positive terms <=3m-1/4. For X>=4m(h-1), the multiplicative inflation is at most exp(1/(12m)) < 12m/(12m-1), since -log(1-z)>z. Thus D<=6m is impossible and D>=6m+1 still holds. In particular for gap four and smaller start >=16(h-1) there must be at least 25 actual adjacent swaps. Both-arm no-drop is essential; not claimed when only the larger source stays above its start. No slope condition is required for this physical extension.

## Exact Ferrers budget DP
At fixed h let cap_r=floor((r-1)alpha), w_r=3^(h-r). Maximize carry difference over two increasing ballot columns p>=q coordinatewise with budget d=sum(p_r-q_r). Any pair with some backwards moves is dominated by replacing its upper column by coordinatewise max of the two columns, keeping q; this is still increasing and its budget is exactly the directed distance.

The dynamic state F_r(p,q,d) is the maximum signed carry difference whose last selected positions are p,q. Initialize F_1(0,0,0)=0. Recurrence
    F_r(p,q,d) = w_r(2^p-2^q) + max_{p'<p,q'<q} F_(r-1)(p',q',d-p+q).
A two-dimensional prefix maximum evaluates the transition in constant time per state. A collision of gap four requires this exact relaxation to reach 4M. Its least adequate d from h=21 through 30 is 65,53,50,46,42,41,39,38,37,37. These are lower bounds, not claimed collision minima. In particular at h=22 the all-size 25 rises to 53 from the actual staircase.

## Exact fiber distance census
For h=21..27, replayed every high carry C>=C_min+4M, pruning by the maximum remaining sum, and decoded C-4kM via successive 2-adic stripping. This independently reproduces Erdős's collision counts and adds directed distance and support. Also independently checked all ballot words through depth 21 by sorting residue banks; h21 alone has 13,472,296 distinct carries before reduction, no collision. Critical first-drop words and words padded with zeros to L=floor(alpha h) have the same carry bank (the latter are strictly ballotted all the way).

| h | high carries | collision pairs | exact min total swaps | exact min directed swaps | exact min forward moved ranks | DP lower bound |
|---:|---:|---:|---:|---:|---:|---:|
|21|12|0|-|-|-|65|
|22|362|5|65|65|20|53|
|23|1993|20|65|65|20|50|
|24|21001|267|65|65|20|46|
|25|259255|2523|64|64|20|42|
|26|1042059|6623|64|64|20|41|
|27|6737183|36260|52|52|20|39|

The h=27 minimum is physically realized with both starts ascending, not just a modular alias. L=42, starts 660878245275, 660878245279 meet at 1145870438699; both never drop below their own starts, and their final parity letters differ, so this is their first synchronous meeting. Exact gap four, 52 adjacent swaps, 24 forward moved odd ranks. Odd positions:
    p=0,1,3,4,5,6,9,11,12,14,15,16,19,20,21,22,25,26,27,30,31,33,34,36,38,39,41
    q=0,1,2,3,4,6,7,9,10,12,13,15,17,18,19,21,23,24,25,27,28,29,31,32,33,38,39
Both paths were replayed in integer arithmetic. Any common extension preserving the multiplier ballot preserves the gap and the transport distance; the exact minimum at larger h may decrease further.

## Replay recipe
For r=0..h-1 compute cap[r] by exact comparison of powers 2 and 3 (not floating point if near an integer), W[r]=3^(h-r-1), tail[r]=sum_{j>=r}W[j]2^cap[j]. DFS growing increasing positions i_r, prune whenever partial carry+tail[r]<M-2^h+4M. At each leaf C, test C-4kM>=M-2^h by retrieving each position via v2 of residual and subtracting W[r]2^i_r. Require strict growth and i_r<=cap[r], with residual zero. For each hit compare positions componentwise, record sum absolute difference, sum positive difference, and count positive differences. Full observed histograms:
[{"h":21,"histogram":{}},{"h":22,"histogram":{"65":1,"69":1,"75":1,"77":1,"81":1}},{"h":23,"histogram":{"65":1,"66":1,"69":1,"70":1,"75":1,"76":1,"77":1,"78":1,"81":2,"82":2,"83":1,"84":2,"86":1,"87":1,"88":1,"98":1,"103":1}},{"h":24,"histogram":{"65":4,"66":4,"67":3,"68":5,"69":7,"70":8,"71":6,"72":8,"73":6,"74":8,"75":9,"76":8,"77":11,"78":12,"79":13,"80":3,"81":12,"82":10,"83":11,"84":10,"85":12,"86":8,"87":7,"88":8,"89":5,"90":2,"91":4,"92":2,"93":6,"94":4,"95":4,"96":4,"97":1,"98":4,"99":1,"100":3,"101":3,"102":1,"103":4,"104":2,"105":3,"106":3,"107":2,"108":2,"109":2,"110":3,"112":4,"114":1,"117":1,"120":2,"124":1}},{"h":25,"histogram":{"64":1,"65":12,"66":13,"67":13,"68":23,"69":30,"70":35,"71":36,"72":39,"73":47,"74":52,"75":63,"76":59,"77":79,"78":75,"79":87,"80":66,"81":86,"82":92,"83":92,"84":93,"85":86,"86":98,"87":73,"88":82,"89":65,"90":59,"91":56,"92":51,"93":60,"94":55,"95":49,"96":53,"97":48,"98":26,"99":28,"100":29,"101":38,"102":28,"103":39,"104":31,"105":25,"106":32,"107":22,"108":22,"109":29,"110":33,"111":24,"112":23,"113":20,"114":18,"115":16,"116":14,"117":13,"118":10,"119":7,"120":10,"121":9,"122":6,"123":9,"124":6,"125":6,"126":5,"127":4,"128":4,"129":3,"130":1,"131":1,"133":2,"135":1,"150":1}},{"h":26,"histogram":{"64":1,"65":19,"66":24,"67":24,"68":38,"69":57,"70":65,"71":69,"72":78,"73":86,"74":102,"75":124,"76":126,"77":151,"78":163,"79":175,"80":161,"81":189,"82":199,"83":206,"84":208,"85":208,"86":216,"87":211,"88":199,"89":181,"90":161,"91":170,"92":159,"93":159,"94":151,"95":151,"96":146,"97":139,"98":116,"99":89,"100":93,"101":97,"102":103,"103":90,"104":95,"105":85,"106":90,"107":75,"108":70,"109":79,"110":92,"111":79,"112":82,"113":63,"114":66,"115":58,"116":56,"117":50,"118":49,"119":38,"120":51,"121":42,"122":36,"123":37,"124":26,"125":28,"126":37,"127":15,"128":17,"129":17,"130":12,"131":6,"132":11,"133":7,"134":6,"135":4,"136":8,"137":4,"138":2,"139":3,"140":7,"141":4,"142":1,"143":2,"144":4,"145":1,"146":1,"150":1,"151":1,"152":1}},{"h":27,"histogram":{"52":3,"53":4,"54":1,"55":6,"56":11,"57":10,"58":11,"59":12,"60":14,"61":24,"62":27,"63":43,"64":51,"65":108,"66":150,"67":168,"68":222,"69":310,"70":357,"71":381,"72":464,"73":499,"74":575,"75":646,"76":668,"77":750,"78":810,"79":875,"80":854,"81":958,"82":955,"83":1031,"84":1010,"85":1060,"86":1032,"87":1053,"88":1009,"89":938,"90":879,"91":838,"92":827,"93":800,"94":818,"95":759,"96":708,"97":707,"98":645,"99":567,"100":548,"101":530,"102":576,"103":549,"104":533,"105":508,"106":498,"107":461,"108":429,"109":408,"110":444,"111":415,"112":439,"113":366,"114":367,"115":347,"116":324,"117":304,"118":285,"119":273,"120":302,"121":255,"122":245,"123":232,"124":199,"125":183,"126":195,"127":161,"128":133,"129":124,"130":126,"131":92,"132":106,"133":84,"134":72,"135":52,"136":56,"137":45,"138":43,"139":43,"140":37,"141":34,"142":22,"143":26,"144":34,"145":19,"146":18,"147":9,"148":10,"149":8,"150":10,"151":3,"152":8,"153":2,"154":5,"155":2,"156":3,"157":3,"159":1,"161":1,"162":1,"163":1,"166":1,"173":1,"174":1}}]

## Three fresh archived mechanisms
- [March staircase Young diagram, tournament DNA and RSK](https://github.com/eliottcassidy2000/math/commit/a68b3b5a78a80fc1338c0b4b030b82a4a967eecd): the adjacent swaps are literally the area between two integer staircases, with the exponential carry as a second register.
- [October balanced mechanical Collatz 3-smooth ladders](https://github.com/eliottcassidy2000/math/commit/cf47d8595837f9cac21c6f95ce05f09ea11e3d80): each unit of staircase displacement is precisely a signed 2^i3^j carry increment, now subject to a global first-hit ballot.
- [Small-excess Busch seam Ferrers rigidity](https://github.com/eliottcassidy2000/math/commit/bd8d2f237d366d5ba1c156d0607363efeedac5d4): the exact low-excess move pattern is rigid long before sufficient congruence is possible.
The same named-area metric also occurs in the #151 binary-matrix Ferrers edit repair, but the legality constraints differ. The short swap boundary is a testable cross-problem dictionary, not a proof of unrestricted clique-transversal or Collatz.
