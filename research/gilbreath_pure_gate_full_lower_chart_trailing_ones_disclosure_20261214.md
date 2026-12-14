# A pure r-way carry has just r distinct lower charts

Combine the [affine chart-fiber lemma](https://github.com/eliottcassidy2000/abstract-structures/blob/7a563defa4dd94c3f6f65937ad86a1d72b401718/abstract-concepts/gilbreath-lower-chart-affine-fibers-and-hidden-degree.md) with the [alternating equal-length gadget](https://github.com/eliottcassidy2000/math/blob/a34a1668c24d28922c7c6b9c5e57c1434d29577c/research/gilbreath_mod32_third_order_carry_and_all_order_pascal_gadgets_20261214.md). Take r+1 pure left/right segments of length L=2^r−1, with joins g_1,...,g_r ordered from apex to source, an even unit source, and all nonjoin signs flat. Let m_j=1 flip join j. At a modulus 2^h, 2<=h<=r+2, set d=h−2.

**The entire positioned chart is equivalent to the count of trailing ones in (m_1,...,m_r), capped at d.** There are exactly d+1 charts. The fiber at t<d fixes the last t signs to one and the next to zero. The last fiber just pins the last d signs to one.

For g_i, expand the signed half-source suffix S_i *before its own sign* in downstream marks. Its term using every downstream mark has coefficient (−2)^(r−i): every retained bridge is pure. Any proper subset joins two or more whole segments into some mixed bridge. If its counts are aL and bL with a,b>0, each of aL,bL,(a+b)L has popcount r. In fact uL consists of binary blocks u−1 and 2^r−u for 1<=u<=2^r. Thus each mixed bridge has 2-adic valuation r, and

    S_i = (−2)^(r−i) product_{j>i} m_j   (mod 2^r).

The two possible outputs of g_i differ by 4S_i, accounting for both the even source and the sign flip. They differ mod 2^h exactly when i>=r−d+1 and all marks farther toward the source are one. Sweep toward the apex: query each distinguishable sign until the first zero, after which no remaining sign can alter its local output. Conversely the chart recovers every queried sign, by comparing its actual output with the two available outputs. This proves both directions of the equivalence.

## What the lower chart buys

An exact parity reader has pointwise cost t+1 for t<d and d for the capped chart: a leaf must lie in its affine fiber, so its codimension is a lower bound; the source-to-apex sweep attains it. For independent signs of flip probability p the expected cost is 1+p+...+p^(d−1), with empty sum 0; the chart's entropy is that number times the binary entropy of p, as the chart is the stopped bit transcript. At p=1/2 the expected cost is 2−2^(1−d), though the worst is d.

At h=r+1 the lower apex is constant but there are exactly r lower charts. The rarest chart has two corners, disclosing exactly r−1 independent marks. Only there does the high apex bit need one more (g_1); elsewhere it is already determined. So the general lower-chart degree bound is attained, even by a family whose average disclosure stays below two bits. This specifies the cost of supplying the chart for the [one-XOR lift](https://github.com/eliottcassidy2000/math/blob/28f3cdab15225905425736ff6e77d33400274c77/research/gilbreath_rule90_high_bit_over_fixed_lower_chart_20261214.md), without contradicting it.

Three atlas moves: [missed interaction](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction) keeps the cube whose proper apex faces agree, [marked path jets](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-path-jet-comparison) keeps the intermediate suffix coefficients, and [fixed-short fiber ledgers](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger) asks which controls can still move on the same chart. Scope: frozen cones, not a law of actual prime signs or an exclusion at the prime-2 wall.

## Exact replay
```js
function replay(r){
 const L=(1<<r)-1,N=(r+1)*L,marks=new Map();
 let j=0;for(let k=1;k<=r;k++){if(k%2===0)j+=L;marks.set(k*L,[j,k-1]);}
 if((r+1)%2===0)j+=L;
 for(let h=2;h<=r+2;h++){
   const d=h-2,H=1<<h,chartToLabel=new Map(),labelToChart=new Map();
   for(let bits=0;bits<1<<r;bits++){
     let y=Array(N+1).fill(0);y[j]=2;
     let text=y.join(",");for(let a=N-1;a>=0;a--){
       const mark=marks.get(a);
       y=y.slice(1).map((v,i)=>((v+y[i])*(mark&&i===mark[0]&&(bits>>mark[1]&1)?-1:1))&(H-1));
       text+=";"+y.join(",");
     }
     let label=0;while(label<d&&(bits>>(r-1-label)&1))label++;
     if(chartToLabel.has(text)&&chartToLabel.get(text)!==label)throw Error("collapsed");
     if(labelToChart.has(label)&&labelToChart.get(label)!==text)throw Error("extra");
     chartToLabel.set(text,label);labelToChart.set(label,text);
   }
   if(chartToLabel.size!==d+1)throw Error("range");
 }
}

for(let r=1;r<=5;r++)replay(r);
```