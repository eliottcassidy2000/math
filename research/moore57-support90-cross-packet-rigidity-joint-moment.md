# Both named coverage banks uniquely determine the opposite five-packet graph

Combine [Hardy's 44-packet hidden-trade threshold](https://github.com/eliottcassidy2000/math/blob/8523bdbf97f1bd6517e1c60c36e009e4d196213c/research/moore57-support90-cross-packet-hidden-trade-44.md) and the [signed second-moment budget](https://github.com/eliottcassidy2000/math/blob/365ba28865c781ffd144f133a03d05fd17b8f76e/research/moore57-support90-joint-signed-packet-second-moment.md). In a hypothetical minimum mod-five Moore eigenword (90 support sites), **the two labeled five-block systems and their two separate named coverage banks uniquely determine the opposite-sign five-packet graph**. This assumes both coverage banks; it does not assert uniqueness from the mixed compression alone or exclude the equality word.

Let s(x) be a five-packet's within-sign degree and t its sum over either sign's 90 packets. The signed Moore identity gives cross degree s(x)+3. If there were a hidden trade, it would change at least 44 packets on *each* side, each replacing at least five cross neighbors. Hence at least 44 packets have s(x)≥2 on both sides. Thus t≥88.

These 44 sites force a higher second moment than the unconstrained balanced estimate. In one sign, `sum s(x)^2 ≥ t+88`, since each s≥2 adds at least two to s²−s. Let p(x) be the common number of plus and minus five-packet neighbors for a two-packet or zero-packet site. The joint identity is
```
sum_(five-packets) s(x)^2 + sum_(two- and zero-packets) p(x)^2 + 7t = 7830.
```
On the 2,025 two-packets the total of p is 2700−5t; applying the integer inequality p²≥3p−2 gives `sum p²≥4050−15t`. On the 955 zero-packets the total is 1710+3t, and p²≥5p−6 gives `sum p²≥2820+15t`. Therefore the left side is at least
`2(t+88)+(4050−15t)+(2820+15t)+7t = 7046+9t ≥ 7838`.
Contradiction.

This closes the trade question for the named coverage data without enumerating the 44×44 boundary catalog. The overlap is the key: the degree demands on the candidate hidden supports have to be paid on both sides of the *same* outside second moment, rather than being treated as an independent static capacity. The individual packet-star read and its residual ambiguities are a separate matter.
