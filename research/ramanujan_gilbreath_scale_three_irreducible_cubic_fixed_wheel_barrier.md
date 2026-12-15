# Irreducible cubics give a full sharp tent on every fixed wheel when 3 divides scale

The growing defect bounds for the [scale branch coprime to 15](https://github.com/eliottcassidy2000/math/blob/629ee5290ae9d9fb718b9ed846d10c1445a690fd/research/weil_gilbreath_four_miss_ramp_windows_791_certificate.md) cannot be transferred to fixed wheels when the scale is a multiple of 3. For **any fixed finite set of odd wheel primes** and **any fixed positive scale s divisible by 3**, infinitely many widths carry a full sharp tent whose every label is a unit on every wheel prime. This includes the two tied end flanks and uses just one turn in the sign word. It says nothing about the labels being prime or consecutive.

Let P be the product of the wheel primes not dividing s (so 3 is not among them). Take any positive q with 2q+1≡0 mod P. Use positive signs for the increasing heights 1,…,q, and negative signs for the decreasing heights q,…,1. In the [sharp-tent template](https://github.com/eliottcassidy2000/math/blob/6377361a3de65faf79c7bd92e2fe6acf3f488259/research/ramanujan_gilbreath_mod_seven_marked_power_scale_slope_and_obstructions.md), the heights in move order are 0,1,…,q,q,…,1,0. On a unit-scale wheel prime p, after move q, the signed heights −q,…,−1 are precisely q+1,…,2q modulo p because 2q+1=0. The final tied flank has signed height zero, which is also 2q+1 mod p. Thus the entire gap sequence, from the first tied flank to the last, has the same residues as an indefinitely rising positive ramp.

Index the two initial equal half-gaps by −1 and 0 and let m be their value. Let u be the first label, before both gaps, and t_h the label immediately after half-gap h. The rising polynomial is
```
t_h = u + 4m + 2hm + s·h(h+1)(h+2)/3,   −2 ≤ h ≤ 2q+1.
```
At p≥5 with s a unit, let x=h+1. Then its zero set is that of
```
3 t_h/s = x³ + (6m/s−1)x + (3u+6m)/s.
```
The two coefficients can be prescribed freely by m and u. Choose any monic irreducible depressed cubic there: a monic irreducible cubic exists over every finite field (take an element of degree 3 in F_(p³)), and translating x removes its quadratic term since p≠3. This forbids every zero on that prime. At each wheel prime dividing s, take m=0 and u=1 modulo that prime. All labels then remain 1. CRT chooses the same m and u for every prime, and they can be lifted to m>0 and arbitrarily large odd u. The signed half-gap profile rises and then returns to m over the integers, so every gap is positive. The width progression is coprime to P, but the construction does not require q itself to be prime.

For example on the wheel 3·5·7·11·13 take s=3, q=2502, initial half-gap 8691 and initial odd label 4369. All 5,008 labels are units on this wheel. The depressed cubics chosen at 5,7,11,13 are respectively x³+x+1, x³+2, x³+x+4 and x³+2. A literal traversal ends at 31,430,878,573.

## The opposite branch is not the same

An exact bare recurrence on {3,a,b} for all 21 pairs a,b in {7,11,13,17,19,23,29} found one extinction within two wheel periods: (a,b)=(7,11), after 143 rising moves. The other 20 finite survival checks are not asserted to persist forever. Therefore any all-unit full tent of width q≥143 whose labels exceed 11 must have at least one of 3,7,11 dividing the scale, even when 5 divides it. This follows by normalizing by s on wheel 231 and considering just the first rising ramp; the bare frontier grants arbitrary initial gap and unit label. It does not conflict with the exact cubic construction, which assumes 3 actually divides s.

```js
function f(ps,cap){const P=ps.reduce((x,y)=>x*y,1),N=BigInt(P),mask=(1n<<N)-1n;let U=0n;for(let x=P-1;x>=0;x--)U=(U<<1n)|BigInt(+ps.every(p=>x%p));
const sh=Array.from({length:P},(_,v)=>BigInt(2*v%P)),rest=sh.map(x=>N-x);let A=Array(P).fill(U),G=Array(P).fill(0n);
for(let q=1;q<=cap;q++){let live=false,h=q%P;for(let v=0;v<P;v++){let a=v+h,b=v-h;if(a>=P)a-=P;if(b<0)b+=P;const z=A[a]|A[b],w=(((z<<sh[v])|(z>>rest[v]))&mask)&U;G[v]=w;if(w)live=true;}if(!live)return q;[A,G]=[G,A];}return null;}
if(f([3,7,11],142)!==null||f([3,7,11],143)!==143)throw Error("231 cutoff");
```

For the full-tent example, initialize g=m,t=u, emit t, then emit the label after the first gap. Apply the signed heights (0,1,…,q,−q,…,−1,0), updating g by s times the signed height and adding 2g to t after every move. This yields exactly 2q+4 labels. The cubic construction proves a fixed-wheel limitation; overcoming it requires a growing sieve, a constraint not captured by fixed local unit tests, or an independent use of consecutiveness.
