# Exact eventual prefactors for cap-three parity fibers

Use the [odd-probe cap-three recurrences](https://github.com/eliottcassidy2000/math/blob/256a874ab6dc9fcbcc5b2d5d2e3d2884d452f835/research/gilbreath-one-parity-cap-three-exact-fiber-entropy.md). With m=n−1, let F(m) and G(m) be the maximal fiber sizes without and with a fixed histogram. There is an exact eventual period: for every m≥16 both obey F(m)=4F(m−5) and G(m)=4G(m−5). The exponential growth rate 4^(1/5) therefore comes with five exact prefactors, not just a bounded error in the logarithm.

Every candidate product in the recurrence is a sequence of completed packets with cost L+1 and weight L, followed by a terminal run of cost t and weight t+1 for F, or max(1,t) for G. A packet of L≥8 can always be beaten: use a weight-4 packet and a packet of weight L−5, at the same total cost; 4(L−5)>L. If t≥7, move five sites of the terminal run to a weight-4 packet; 4(t−4)>t+1 and 4(t−5)>t, so the old candidate cannot maximize either recurrence. Thus only packet costs 2,…,8 and terminal costs ≤6 remain.

For every packet length L≠4, L⁵<4^(L+1); therefore five repeated packets of the same L can be improved by replacing them with L+1 weight-4 packets at equal cost. If an optimum has no weight-4 packet, it can have at most four of each other allowed size. This alone gives m≤6+4(2+3+4+6+7+8)=126. Consequently both recurrences satisfy the period relation at least for m≥127: every optimum then contains a weight-4 packet and one can also always append such a packet to an optimum for m−5.

An exact finite replay pushes the threshold down to 16 for both; the common onset is sharp because G(15) differs from 4G(10) and obtains the residues:
```js
const F=[1n],G=[1n];
for(let m=1;m<=131;m++){
 F[m]=BigInt(m+1);G[m]=BigInt(m);
 for(let L=1;L<m;L++){
  const a=BigInt(L)*F[m-L-1],b=BigInt(L)*G[m-L-1];
  if(a>F[m])F[m]=a;if(b>G[m])G[m]=b;
 }
}
for(let m=16;m<=131;m++)if(F[m]!==4n*F[m-5]||G[m]!==4n*G[m-5])throw Error(m);
if(G[15]===4n*G[10]&&F[15]===4n*F[10])throw Error('onset');
console.log(F.slice(16,21).map(String),G.slice(16,21).map(String));
```
The finite check and eventual bound cover all m. This is an exact integer-front result for one parity of chosen probes, not a reconstruction theorem for actual primes.
