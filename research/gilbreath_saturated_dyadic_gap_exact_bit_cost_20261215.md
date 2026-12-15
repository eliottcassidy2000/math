# Exact saturated bit budget for every dyadic two-output gap

This counts the **sum of correction bits** after saturation, not addresses at the penultimate threshold. The [penultimate address optimizer](https://github.com/eliottcassidy2000/math/blob/25ff7a238a528c2722d6bd3fb7c110e02fbd16b0/research/gilbreath_penultimate_carry_layer_all_two_output_extremizers_20261215.md) switches to gap two. It does not lower the bit budget: the independent [all-precision adjacent-versus-two theorem](https://github.com/eliottcassidy2000/math/blob/da2d6009ac7d89f9f1a7db0aee15b5f29ef4beaa/research/gilbreath-adjacent-beats-gap-two-all-dyadic-bit-precisions.md) shows that at every precision. The formula here covers **every dyadic gap at every saturated precision**.

At depth N=2^k take starts 0,d with d=2^s, 0≤s≤k, and a modulus 2^(L+1) with L≥k (all physical sites active). The exact excess bits over adjacent starts are
```
(L−k/2) (d−1)(N−d/2) + E(k,s)
E(k,0)=0
E(k,s)=4 E(k−1,s−1)+2^(s−1)(k+3−s)/2−1    if s>0.
```
Thus gap one wins, and gap two is strictly second among dyadic gaps. For gap two the excess at first full saturation is exactly kN/2, and each additional precision bit increases that excess by N−1. At the immediately preceding layer subtract N−1, giving (k−2)N/2+1 bits, or 769 at depth 256. This last consequence agrees with the already established two-gap law. Arbitrary nondyadic gaps below saturation are outside this theorem.

## Proof from splitting the actual rows

Let V_k(d) be the sum over all sites of the minimum borrow count from the two starts. In full support the bit budget is L times the address count minus V_k(d). The excess address count relative to d=1 is D_k(d)=(d−1)(N−d/2) for d≤N: row u has u+1+min(d,u+1) sites.

For d=2h, put M=N/2. In an odd Pascal row u=2g+1 both offset parities are copies of row g; in an even row u=2g its even offsets are another copy. Its odd offsets exist for g>0, and at offset 2t+1 the valuation is
```
pop(2t+1)+pop(2g−2t−1)−pop(2g)
= W(g−1,t)+1+v₂(g).
```
Consequently the odd offsets in even rows are the high-row bank for row g−1 with one constant surcharge. The last high row g=M−1 has zero surcharge at all offsets and can be omitted from the fourth copy. Thus
```
V_k(2h) = 4 V_(k−1)(h) + U(M,h),
U(M,h) = ∑_(1≤g<M) (g+min(g,h))(1+v₂(g)).
```
For dyadic h≤M, evaluate by summing over the positive multiples of each power of two:
```
U(M,h)=(M/2+h)(2M−2−log₂ M)−(h/2)(2h−2−log₂ h).
```

For d=1 the [two-polynomial histogram](https://github.com/eliottcassidy2000/math/blob/592711e6278608256dfbee2d1768069452e1707a/research/gilbreath_all_precision_carry_histogram_two_polynomials_20261215.md) gives V_k(1)=3∑_(0≤j<k) P'_j(1). The two-state matrix [[3,z],[1,3z]] at z=1 has eigenvalues 4 and 2. Differentiating its j-th power gives
```
P'_j(1)=((j−3)4^j+(j+3)2^j)/4,
V_k(1)=((3k−13)4^k+9(k+1)2^k+4)/12.
```
Subtract the full-support cost of d=1 from d=2^s, then substitute the recurrence for V_k(2h) and the displayed closed sums. Equivalently define E(k,s)=(k/2)D_k(2^s)−[V_k(2^s)−V_k(1)]; this gives precisely the recurrence above. For s≥1 each increment is positive because k≥s. For s=1, E=k/2. For d≥4 the address excess already satisfies D_k(d)≥3(N−2)>N−1 for N≥4, and E(k,s)>k/2. Hence no larger dyadic gap can tie the second place at L≥k.

This remains a formal named-read calculation, not a sign-distribution result or a claim about the unit wall.

## Replay
Compared the saturated formula with direct windows for all 44 dyadic depth-gap choices through depth 256.
```js
function pop(n){let a=0;for(;n;n&=n-1)a++;return a;}
const p=m=>((m-3)*4**m+(m+3)*2**m)/4;
const V=k=>3*Array.from({length:k},(_,m)=>p(m)).reduce((v,w)=>v+w,0);
function E(k,s){if(!s)return 0;return 4*E(k-1,s-1)+2**(s-1)*(k+3-s)/2-1;}
let checks=0;
for(let k=1;k<=8;k++)for(let s=0;s<=k;s++){
 const N=2**k,d=2**s;let bits=0,sites=0;
 for(let u=0;u<N;u++){
   for(let x=0;x<=u+d;x++){const live=[x,x-d].filter(v=>v>=0&&v<=u);
     if(live.length){sites++;bits+=k-Math.min(...live.map(v=>pop(v)+pop(u-v)-pop(u)));}
   }
 }
 const D=(d-1)*(N-d/2);
 const adjacentSites=N*(N+3)/2;
 if(sites!==adjacentSites+D||bits!==k*adjacentSites -V(k)+k*D/2+E(k,s))throw Error([k,s,bits,sites]);
 checks++;
}
console.log({checks});
```
