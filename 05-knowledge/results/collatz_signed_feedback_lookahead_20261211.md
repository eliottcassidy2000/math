# Adaptive signs beat the two-step barrier in signed ternary Collatz readout

**Proved with exact translation certificates.** In the inverse ternary readout game where each odd move may use either \((3x+1)/2\) or \((3x-1)/2\), the optimal worst-case online rate is exactly 2 steps per stripped digit with at most six visible digits. It first drops below 2 at **seven visible digits**, to \(11/6\). At eleven visible digits it is exactly \(17/10\), with the all-horizon upper bound \(\lfloor(17n+21)/10\rfloor\) on \(n\) strips. These bounds are for sign feedback, not the ordinary \(+1\) Collatz map. Preassigned alternating signs are separately tested and do not have the same rate.

## 1. Reverse-cycle offers when the sign is allowed to change

Use the setup of the [ordinary lookahead game](collatz_ternary_exact_lookahead_games_20261211.md), keeping \(d\) ternary digits and revealing a fresh one before each inverse strip, at modulus \(3M\) with \(M=3^d\). After \(e\ge1\) inverse doublings, write \(u=2^e v\). The eligible sign is uniquely \(\sigma=1\) if \(u\equiv1\bmod3\) and \(-1\) otherwise. The strip offer goes to \(z=(u-\sigma)/3\bmod M\) if it is a unit. Thus in the full doubling cycle the forbidden offer positions are just \(u\equiv\pm1\bmod9\). There is a legal offer within either the first or the second doubling: at a forbidden \(u\), the next \(2u\equiv\pm2\bmod9\) is not forbidden. This proves the universal greedy upper bound \(2n\), but it does not prove it is best.

For a terminal payoff array \(A\), the unrestricted positive-\(e\) minimum is computed by the same reverse-cycle sweep as in the ordinary game. At each residue compare continuing to the next doubling or taking the current signed offer, and start the backward sweep at a least finite offer. Then maximize over the three possible newly revealed digits. The sweep includes **every** inverse gap: once a full cycle has elapsed, the destinations repeat and the extra steps can never help. As before, the adversarially revealed digits are consistent with a single initial high-precision residue because the inverse maps have unit slope after allocating the required powers of 3. This is an online model, not the fully informed minimum.

## 2. Exact rates, and why a predetermined sign pattern is different

If an exact vector identity \(V_{h+b}=V_h+c\) holds for the value iteration, translation equivariance gives the rate \(c/b\). The [replay](../../04-computation/experiments/collatz_signed_feedback_lookahead_20261211.js) checks all entries, and includes 960 controls against direct all-gap minimization in the two signed models. At feedback depths \(d=1,\ldots,5\), \(V_{36}=V_{35}+2\), so the two-step upper bound is sharp there. At larger tested depths the full identities are:

| Retained digits \(d\) | Exact drift | \(h\to h+b;\,c\) |
|---:|:---:|:---|
| 6 | \(11/6\) | \(35\to41;\ 11\) |
| 7 | \(9/5\) | \(35\to40;\ 9\) |
| 8 | \(33/19\) | \(35\to54;\ 33\) |
| 9 | \(19/11\) | \(35\to46;\ 19\) |
| 10 | \(17/10\) | \(35\to45;\ 17\) |

At \(d=10\), the maximum of \(10\max_y V_n(y)-17n\) over the initial segment and a complete period is 21, so it is 21 over all horizons. This gives the stated additive bound for a remaining-horizon policy.

To model signs preassigned to alternate by strip, normalize the current residue by multiplying it by the current sign. Now every eligible numerator must have \(\sigma=+1\), but the following normalized state is the **negative** of the unit reached by the \(+1\) inverse strip. This gives another exact one-step game with the same sweep. The tested rates at \(d=5,8,10\) are respectively \(22/9,16/7,42/19\), with exact shifts \(30\to39\), \(50\to57\), and \(65\to84\) and respective costs \(22,16,42\). At \(d=8\) the ordinary always-plus rate \(9/4\) is even slightly better than the alternating rate \(16/7\). This isolates feedback, not just a change of sign convention, as the operation responsible for the sharp drop in the signed game.

## 3. Scope on actual signed paths

To read a unit modulo \(3^r\), strip \(r-1\) digits using the feedback policy; the last remaining unit modulo 3 is obtained from 0 in one signed odd step by choosing the sign. Reverse the selected schedule. There is a unique dyadic start cylinder for the recorded word, because at each step the odd slope makes the next parity constraint one fresh bit, exactly as in the ordinary cylinder proof. Combine it by CRT with \(x\equiv3^r\bmod 3^{r+1}\). This supplies an actual positive odd start of exact 3-adic valuation \(r\), whose \(\pm\)-shortcut trajectory has \(r\) odd moves and length at most
\[
                 \left\lfloor (17(r-1)+21)/10\right\rfloor+1 .
\]
The signed rule preserves positivity on positive integers. The [signed table atlas, S255](../../00-navigation/S255.md), treats the \(+1\) and \(-1\) sheets individually; here their simultaneous availability changes the optimization. The comparison does not replace either sheet by the other or convert this signed word into an ordinary Collatz trajectory. Whether predetermined sign schedules can achieve anything like the feedback rate remains a separate question.
