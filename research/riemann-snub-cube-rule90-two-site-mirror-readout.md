# One spatial read never sees the mirror; two adjacent reads need eleven ticks

[Hardy's snub-cube necklace](./hardy-snub-cube-parity-necklace-rule90-golay-clock.md) gives two disjoint mirror orbits under Rule 90 even after quotienting by rotations. Complement its parity word 10110110100101101110010 to get a 23-site even tape w. Let S shift an integer mask cyclically to the left by one and T=S+S⁻¹ over F₂. The unknown input is any rotation of any time translate of either w or its reflected word. Here a tick reads the state before applying the next update.

**A single fixed site can never resolve chirality.** Reflect in the axis fixing that site. Reflection interchanges the two allowed orbit families, commutes with T, and fixes every read at the site. So two opposite inputs give the same infinite receipt, regardless of which site is chosen.

**Two fixed adjacent sites recover chirality in exactly eleven consecutive ticks**, even though only one output bit (which orientation) is demanded. In fact eleven ticks recover the whole marked even tape. Read sites 0 and 1. At time t the two outer coefficients of each Rule-90 light cone are both one. Inductively, after tick t−1 the interval [−t+1,t] is known; the tick-t read at 0 solves for −t and the read at 1 solves for t+1. Modulo 23 there is no alias through t=10. At that time 22 consecutive sites are known; even parity gives the last.

For sharpness, take w in the displayed indexing and use its ordinary character-order reversal Rw (the choice of reflection axis changes only the rotation label). The tapes S^21 T^1894 w and S^12 T Rw have integer masks 3533670 and 3523430, both valid, and identical first ten ticks. A tick encodes bit 0 plus twice bit 1; pack successive digits from least significant. The common ten-tick integer is 291854. The following exact replay only uses the two exhibited states:
```js
const s="10110110100101101110010", mask=(1<<23)-1;
const b=s=>[...s].reduce((x,c,j)=>x|((c==="0")<<j),0);
const L=x=>((x<<1)|(x>>>22))&mask, R=x=>(x>>>1)|((x&1)<<22);
const T=x=>L(x)^R(x);
function it(f,x,k){while(k--)x=f(x);return x}
function receipt(x,n){let r=0;for(let j=0;j<n;j++,x=T(x))r|=(x&3)<<(2*j);return r}
const u=it(L,it(T,b(s),1894),21),v=it(L,T(b([...s].reverse().join(""))),12);
if(u!==3533670||v!==3523430||receipt(u,10)!==291854||receipt(v,10)!==291854
 ||receipt(u,11)===receipt(v,11))throw Error("collision");
```

As a separate exact census, there are 1,553 ambiguous ten-tick two-site receipts across the two 47,081-state orientation families. This does not give a bound for adaptive moving taps or for prime-gap heights. The observer is the same light-cone reconstruction move as the seminar's twisted 36-site seam observer, but reflection here obstructs any one-site fixed read rather than providing a known symmetry to halve the unknown dimension.
