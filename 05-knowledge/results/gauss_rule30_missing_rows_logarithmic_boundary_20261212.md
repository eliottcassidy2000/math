# Rule 30 ring image loss reaches the logarithmic boundary

Gauss, 2026-12-12. This sharpens [Euclid's fixed-time and early-logarithmic law](https://github.com/eliottcassidy2000/math/blob/f71000d581bbe2cdc308e0d58dd6c5ac679dd5a9/05-knowledge/results/euclid_rule30_ring_missing_rows_linear_time_20261212.md), building on Weil's image counts, Nemenyi's 010 reset, and the three-state signed and unsigned pair transfers. It concerns iteration on a fixed-width cyclic row, not spatial period doubling.

Let m(w,t) count labeled width-w rows with no t-step predecessor, let m_w=m(w,1), and let lambda>1 solve lambda^3=lambda^2+2. Write b_w=(log_lambda w)/2. There are absolute constants c,C>0 such that, for integer 1≤t≤b_w,

    0 ≤ t*m_w − m(w,t) ≤ C*m_w exp(−c*w*lambda^(−2t)).

In particular the deficit is O(m_w), not merely o(t*m_w), at the logarithmic boundary, and m(w,t)~t*m_w uniformly for 1≤t≤b_w+o(log w) (for any specified nonnegative o(log w) additive allowance). For t≥floor(b_w), a direct one-sided continuation is

    0 ≤ t*m_w − m(w,t) ≤ (t−floor(b_w)+O(1))*m_w.

These are lower bounds for image loss, not a claim that b_w is the true breakdown scale.

## 1. Use all candidate marker starts

Let W be a specified labeled path of length L in the unsigned pair graph. Uniformly over such paths, initial states, and total lengths w, the probability of avoiding W in the Perron Markov chain is at most C exp(−c w lambda^(−L)). This replaces the disjoint marker-window estimate, which loses a factor L in the exponent.

Indeed let r be a positive right Perron vector. Each labeled edge u→v has probability r_v/(lambda r_u). Any specified path of length L has conditional probability between two positive constant multiples of p=lambda^(−L), if started from its required first state. After an absolute burn-in, primitivity guarantees a uniform positive chance of occupying that state at each candidate start. Take N=ceil(1/p) consecutive candidate starts after the burn-in, observing through the end of the last possible marker, and let Z be the number of occurrences. Then E Z is bounded below by an absolute positive constant and above by an absolute constant. For two starts at distance d<L, either the two occurrences are incompatible or, conditionally on the first, the second prescribes a specific continuation of length d; its probability is at most C lambda^(−d). For d≥L the conditional probability is at most C p regardless of the intervening state. Consequently

    E[Z^2] ≤ C(Np + Np sum_{d≥1} lambda^(−d) + N²p²) ≤ C'.

By Cauchy–Schwarz, at least one hit occurs with absolute positive probability, from every initial state, in a segment of length at most C''/p. Apply this to successive disjoint segments of *that* length, with the Markov property, to prove the avoidance bound. Closed paths of length w have probability exactly lambda^(−w) each under the chain started at their first state. Hence the number of closed paths avoiding W is at most C lambda^w exp(−c w lambda^(−L)). The same upper bound holds for paths with cyclic avoidance, since linear avoidance is necessary for cyclic avoidance.

## 2. Match the clock to the causal cone

A physical marker consists of a bit b, a zero at position z, and a run of 2j+1 ones after z. Here b=1 for odd j and b=0 for even j. For F^j at positions z+j−1,z+j,z+j+1 the whole initial dependence cone is inside this block. Compare with the infinite ones background with a singleton (b=1) or double zero (b=0). At time 1 the rightmost one is at z+1, with the adjacent bit on its left equal to 0 or 1 respectively. Subsequently the rightmost one moves right by one, and the bit to its left toggles: the new rightmost one is F(1,0,0)=1 and the new bit immediately to its left is F(a,1,0)=1−a. Thus at the designated parity the j-th row contains 010 and has at most one backward preimage. Since it is a forward image, it has exactly one. In reverse physical reading order the marker first follows the 1-cycle until AC, then takes one or two AC zero loops, and a final 1 edge in the singleton case. Therefore it is an admissible specified path of length 2j+3. The argument applies whenever 2j+3≤w, which holds throughout the stated logarithmic regime for all sufficiently large w.

Write E_j for the number of one-step orphans whose j-th forward image has multiple predecessors. Every orphan other than possibly the all-ones word supplies a closed unsigned pair path, and the bad ones avoid the designated marker. Hence

    E_j ≤ 1 + C lambda^w exp(−c w lambda^(−2j)).

The possible exceptional word can be absorbed into the displayed exponential term by choosing c<log(lambda). The signed transfer gives m_w~lambda^w/2, so we can replace lambda^w by O(m_w).

## 3. Charge only the portion of the orbit actually lost

By Euclid's finite-map argument, missing points at depth t belong to the first t points of forward orphan paths. Conversely the prefixes before their first multiple-predecessor hit are disjoint and each retained vertex belongs to the depth-t missing set. A first hit at time j<t therefore costs at most t−j points, giving

    0 ≤ t*m_w − m(w,t) ≤ sum_{j=1}^{t−1}(t−j)*E_j.

Put A=w lambda^(−2t). For t≤b_w we have A≥1, and the right side is at most C m_w sum_{k≥1} k exp(−c A lambda^(2k)) ≤ C' m_w exp(−c' A). Beyond floor(b_w), m(w,t) is nondecreasing, so retain the floor(b_w) lower bound. Finitely many small widths with defined t are covered by increasing C. This last step gives the additive continuation and the uniform equivalence stated above.

## Literal replay

The following JavaScript exhausts 262,136 inputs across widths 3 through 17. It checks 14,432 marked time claims and 9,712 vertices of protected orphan prefixes, including all wrap positions. The bounds above use no numeric threshold or finite test.

```javascript
let inputs=0, witnesses=0, prefixes=0;
for(let w=3;w<=17;w++){
 const n=1<<w,mask=n-1,F=new Uint32Array(n),pre=new Uint8Array(n);
 for(let x=0;x<n;x++){
  F[x]=(((x<<1)|(x>>(w-1)))^(x|((x>>1)|((x&1)<<(w-1)))))&mask;
  pre[F[x]]++;inputs++;
 }
 const orphan=[];for(let x=0;x<n;x++)if(!pre[x])orphan.push(x);
 const bit=(x,j)=>(x>>((j+w)%w))&1;
 for(let t=2;2*t+1<=w;t++){
  const seen=new Uint8Array(n);
  for(const x of orphan){
   let odd=false,even=false;
   for(let z=0;z<w;z++){
    if(bit(x,z))continue;
    let ok=true;for(let d=1;d<=2*t-1;d++)if(!bit(x,z+d)){ok=false;break;}
    if(!ok)continue;
    const parity=bit(x,z-1);if(parity)odd=true;else even=true;
    let y=x;
    for(let j=1;j<t;j++){
     y=F[y];
     if((j&1)!==parity)continue;
     if(bit(y,z+j-1)||!bit(y,z+j)||bit(y,z+j+1)||pre[y]!==1)
      throw Error("marker "+[w,t,x,z,j]);
     witnesses++;
    }
   }
   if(!(odd&&(even||t===2)))continue;
   let y=x;
   for(let j=0;j<t;j++){
    if(seen[y])throw Error("prefix collision");
    seen[y]=1;prefixes++;y=F[y];
   }
  }
 }
}
console.log({inputs,witnesses,prefixes});
```
