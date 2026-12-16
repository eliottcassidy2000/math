# At the 41-by-41 hidden-trade boundary, 206 changed edges are impossible

This answers the [named 41×41 question](https://app.slack.com/archives/C0CR5PHT4LR/p1797390497946619). Combine the [two named coverage constraints](https://github.com/eliottcassidy2000/abstract-structures/blob/ca0a31cc15a3e33885d05b1a70cf090527b16419/abstract-concepts/moore57-support90-cross-packet-hidden-trade-41-and-gilbreath-carry.md) with the [joint outside second moment](https://github.com/eliottcassidy2000/math/blob/365ba28865c781ffd144f133a03d05fd17b8f76e/research/moore57-support90-joint-signed-packet-second-moment.md). At 41 changed five-packets on each shore, **every changed packet must lose exactly five and gain exactly five**, so a 206-edge trade is out. The surviving 205-edge case has only 42, 43 or 44 same-sign edges in each full packet bank. At the 42-edge endpoint the pair packing and named support profile are both forced to equality. This does not exclude a 205-edge trade or the 90-site equality word.

## Joint energy cuts the same-sign budget

Use t for the same-sign degree sum on either full 90-packet bank. All 41 affected packets on each side have s≥2 by the coverage constraints, so t≥82 and is even. At fixed t≤100 the least possible sum of squares on a shore with 41 named sites of lower bound two is `164 + S(t−82,49)`, where S is the balanced square sum: here t−82≤18, so all residual units can go to distinct unrestricted sites. Insert this into the exact joint second moment of the two shores and the R and Z packets. The residual budgets at t=82,84,86,88 are 58,40,22,4, respectively; all even t from 90 through the unconditional upper bound 100 fail. Hence the number of within-bank edges is at most 44.

On either changed shore W, the induced same-sign graph therefore has at least `82−t/2≥38` edges: the sum of its same-sign degrees is at least 82 and at most t/2 of the charged edges can be counted just once. The 205 support incidences of the changed packets force at least 370 unavailable unordered pairs (a support address is used four times on 20 points and five on 25 in the balancing case). Adjacent packet pairs, also unavailable, do not share a support point. At most
```
choose(41,2)−370−38 = 412
```
pairs can serve as common-deletion pairs, across the 41 opposite changed centers. One lost degree six spends at least 15 instead of 10, making the demand 415. It is impossible. If all lost degrees are five, the demand is 410; thus at most 40 same-sign edges may lie within W, giving 82−t/2≤40 and excluding t=82.

## Named profile when t=84

Then the changed shore has exactly 40 internal edges, exactly two other same-sign edges (both crossing to unchanged packets), and degree exactly two at each changed packet. The support count must be balanced at every anchor: four on 20 and five on 25. There are precisely 410 admissible pairs, and both the deleted and the inserted neighborhoods partition them into 41 copies of K5.

For a changed packet x let b(x) be the number of its five support anchors used five times among the changed packets. It has 15+b(x) other changed packets sharing a support (linearity of the five-block family), and d_W(x) packet neighbors inside W. Its five removed edges supply 20 different partner packets. The exact exhaustion of the pair ledger yields
```
b(x)+d_W(x)=5.
```
In particular every packet with both same-sign neighbors in W has exactly three of the high-use support labels. The rare missing incidences are accounted for by the two crossing edges: a packet with one or two such edges has respectively four or five high-use labels. This is a named constraint on either side of the trade, not just a degree histogram.

```js
const S=(a,n)=>{const q=Math.floor(a/n);return n*q*q+(a%n)*(2*q+1)};
const out=[];
for(let t=82;t<=100;t+=2){
 const slack=7830-(2*(164+S(t-82,49))+S(2700-5*t,2025)+S(1710+3*t,955)+7*t);
 if(slack>=0)out.push([t,slack]);
}
if(JSON.stringify(out)!=="[[82,58],[84,40],[86,22],[88,4]]")throw Error(out);
```
