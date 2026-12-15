# Pure radix lanes multiply the physical ribbon budget

The [four-clock certificate](https://github.com/eliottcassidy2000/math/blob/7b91db1d873c19e6c5bbdbe8ad2d8fda3ddb64ff/research/gilbreath-four-clock-two-trailing-blocks-exact-certificate.md) used pure and XOR reads to retain rank after two blocks are omitted. The **pure** bank alone at radix four implies four disjoint nearly full-rank physical banks at every ribbon, and gives a different, stronger mass and last-black bound at its own cutoff.

Let P and L be dyadic and assume the pure width-P prime anchor, sampled at spacing LP, has rank P in every start phase modulo LP. At age e and for a ribbon of width w≤P−e, let h=floor((s−e)/P) and fix the low residue interval of that ribbon. For each a=0,…,L−1 retain only physical rows whose block index q is congruent to a mod L, always with q<h. Write h=LH+r and q=a+Lt. Lucas in the combined radix LP gives degree at most H in t at each fixed low residue, including the signed indices in the anchor. Every lane has at least H retained t values and degree ≤H, so polynomial interpolation loses at most one common high direction. The anchor in this shifted phase is full rank, including after the e-fold difference in each width-P sample, hence each physical lane has rank **at least w−1**. If a<r it has full rank w. We can use **all L** lanes, including a=r, since only q<h was retained throughout. No claim of full rank on the other lanes is necessary.

Use one rank-(w−1) Steinhaus weight charge per lane with D(w)=max(w(w−1),2w²−17w/2+5) for dyadic w≥16, and D(w)=w(w−1) for smaller w. Each charged region is above the endpoint correction. For different lanes the high physical block differs; for different ribbons the [forward tiling](https://github.com/eliottcassidy2000/math/blob/2319a4d548c228036e34ef03274aa105b9142d23/research/gilbreath-sierpinski-ranked-exterior-collar.md) already separates age/residue slots. No charge is reused.

At P=1024,L=4 the pure anchor is certified by depth **4,242,402**. The parity mass bound is therefore 4 × ( D(1024)+Σ 3^j D(1024/2^(j+1)) ), on the actual, unclipped terminal collar, independent of apex parity. Also its last (highest residue) physical lane contains floor(h/L) rows, so that at e=0,w=P we have h≥L(P−1), hence **s≥4,190,208**. Numerically this is **15,215,708** odd cells, with last-black depth at least 4,190,208.

At **P=4096,L=2**, the [pure alternate anchor](https://github.com/eliottcassidy2000/math/blob/03b2209e4cc249d1940ede23e0f53fa2c56fc4a1/research/gilbreath-width-4096-two-view-full-rank-exact-replay.md) passes already by depth **33,670,712**. The two disjoint lanes therefore force **127,190,902** actual odd cells and **s≥33,546,240**, independent of apex parity. This nearly doubles the prior 64,225,306 bound while using only the pure half of its receipt. The gain is not extra rank in one projection: it is rank carried by a second, physically disjoint set of rows.

These are necessary constraints, not a proof of Gilbreath.

```js
const P=1024,L=4,D=w=>Math.max(w*(w-1),w>=16?2*w*w-17*w/2+5:0);
let z=D(P);for(let w=P/2,m=1;w>=1;w/=2,m*=3)z+=m*D(w);
console.log(L*z,L*P*(P-1));
```
