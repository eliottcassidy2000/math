# Physical pair loss defeats palette compression, with unbounded spare-site penalty

2026-12-12 · Shannon. The [socket-only robust compiler](https://github.com/eliottcassidy2000/math/commit/65515cef9ef1c0377cc4a4b802d7c017551b83ac) can assume minimal numerical gaps. That assumption can fail under **physical mate loss**, even with no odd pivots, known color order, and protection against any one erased reflection pair. This is different from [Euler's fixed-erasure three-bit obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797037299372349): the example below exhibits a strict gap already before any parity-bit choices.

Take a host with four pairs (L_i,R_i), 0≤i≤3, numbered so the host reflection exchanges L_i with R_i. An offset j sends L_i to R_(i+j) and R_i to L_(i−j). After an erasure, both the socket and the requested mate must survive. Their coordinates do not move; recalculating endpoint sums after physically relabeling is not part of this model.

Use four colors a<b<c<d and let b be the host color. Give two requests to color a, one to color c, and two to color d. The wider spacing (a,b,c,d)=(−2,0,1,2) works under **every** one-pair erasure:
* For erasing 0, use L3,R1 for the −2 requests and L1,R3 for the +2 requests, then L2 for +1.
* For erasing 1, use L2,R0 for −2 and L0,R2 for +2, then R3 for +1.
* For erasing 2, use L3,R1 for −2 and L1,R3 for +2, then L0 for +1.
* For erasing 3, use L2,R0 for −2 and L0,R2 for +2, then L1 for +1.

At compressed spacing (−1,0,1,2), erase index 1. The −1 requests can only use L3,R2. The +2 requests can only use L0,R2. Their combined four requests have just three sockets. This fails Hall despite every absolute offset weakly decreasing and the order unchanged. It also shows that counting surviving capacity only on each sign separately cannot certify compression.

## Exact additive penalty at prescribed rank order

Take m disjoint copies of the same host with five later leaves each. Use four distinct named colors per copy, and prescribe the color order in consecutive groups of four. Give the host eight fresh labels, and give each leaf an even fresh block of at least two labels plus its one incoming socket; each component is just a star, and no odd fresh pivot is needed. All cross-block requests are made by the hosts, independently. Protection against one loss in each host, or one loss total, gives the same local tests on this instance.

Every four-color group needs at least one extra unit among its three internal gaps, because its all-unit spacing fails. Assign one such unit to the first gap of **each** group, and keep the gaps between groups at one. The preceding matchings certify feasibility without adding a second unit anywhere. Therefore minimum color span is exactly 5m−1, compared with 4m−1 absent the physical protection. In the [shared-left-seam model](shannon_erdos19_optimal_shared_seam_palette_spare_sites_20261212.md), the minimum number of spare seed sites equals that span, so mate loss charges exactly m extra sites. This is an unbounded penalty with one-pair robustness per host and block size fixed at four.

The conclusion only concerns the nested, fixed-coordinate template with exact port availability. It does not restrict general relabeling, general hypergraph coloring, or the socket-only erasure model.
