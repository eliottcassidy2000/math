# Sharp small-scale uniformizer precision for the dyadic quartic reader

This distinguishes a prefix of uniformizer digits actually read from [compression after the mod-4 packet has been read](https://github.com/eliottcassidy2000/math/commit/a7a8c4433de8911928184d35b56d896d7bd9a537).

Let d be dyadic, zeta primitive of order 2d and pi=1-zeta. Let A=pi P(zeta)/2 for the signed half-word and psi(A)=A^3 tau(A), tau(zeta)=zeta^(-3). Write R(d) for the least r such that psi(A) mod pi^r distinguishes every rotation class. Exact finite calculation gives R(4)=7, R(8)=13, R(16)=26. Unlike a coefficient-wise bit bound, one pi-digit is one binary digit. The two-bit coefficient bound is r=2d.

**A true infinite lower bound:** R(d) >= 25d/16+1 for every dyadic d>=16. At d=16 two nonrotational half-words have negative-bit masks 248 and 270, with bit zero the first site. Their packet difference in the zeta basis is
```
4,-22,36,-4,6,-12,0,0,0,-6,12,-12,6,-8,0,16
```
and its pi valuation is exactly 25. Repeat each site b=d/16 times; the normalized source coefficient and packet both substitute zeta -> zeta^b since the replication sum telescopes against pi. In the cyclotomic extension the valuation is multiplied by b. The original two are not rotations and repeating sites cannot make them so: any rotation of the replicated clock moving the set of transitions to the other one must be by a multiple of b, since transitions occur only at multiples of b and neither clock is constant. This proves the infinite bound.

## Two different tests

One may instead ask that a truncated packet determine the rotation class of a normalized source *regardless of arbitrary lift* of that source mod 2. The exact criterion is
```
|psi(G) mod pi^r| / |psi(J) mod pi^r| = 2^(d-1-log2(d)),
G=(Z[zeta]/4)^*, J=1+2Z[zeta] mod 4.
```
Indeed this is the order of the image of the physical source class group after quotienting out lift choices; it is maximal iff that quotient map is injective. The unit filtration gives one binary quotient at each layer. Maintain a pivot for the earliest nonzero digit, reduce by prior pivots, and when adding a pivot enqueue its square. This counts the image order in every prefix simultaneously. The measured robust thresholds at d=4,8,16,32,64,128 are 7,14,28,56,112,224. The formula 7d/4 is an observation, not proved in general. It exceeds the genuine signed-word threshold already at d=8.

## Replay of physical word census

```js
d=>{const mask=(1<<d)-1,rot=x=>((x<<1)&mask)|(((x>>(d-1))^1)&1), seen=new Set(),tab=new Map();
function mul(a,b){const c=Array(d).fill(0);for(let i=0;i<d;i++)for(let j=0;j<d;j++)c[(i+j)%d]+=(i+j>=d?-1:1)*a[i]*b[j];return c.map(x=>x&3);}
function divpi(c){const b0=(c[0]-c.slice(1).reduce((a,b)=>a+b,0))/2;const b=[b0];for(let i=1;i<d;i++)b[i]=b[i-1]+c[i];return b;}
let max=0,ans=[];
for(let u=0;u<=mask;u++){if(seen.has(u))continue;let v=u;do{seen.add(v);v=rot(v);}while(v!==u);
const p=Array.from({length:d},(_,i)=>1-2*(u>>i&1)), a=p.map((x,i)=>(x-(i?p[i-1]:-p[d-1]))/2),t=Array(d).fill(0);a.forEach((x,i)=>{const j=(2*d-3*i%(2*d))%(2*d);t[j%d]=j>=d?-x:x});let z=mul(mul(mul(a,a),a),t),s="";
for(let j=0;j<2*d;j++){const b=z.reduce((a,b)=>a+b,0)&1;s+=b;z[0]-=b;z=divpi(z).map(x=>x&3);}
for(let j=max+1;j<=2*d;j++){const k=s.slice(0,j);if(tab.has(k)){max=j;ans=[tab.get(k),u];}else break;}
for(let j=1;j<=2*d;j++)tab.set(s.slice(0,j),u);
}return {d,max,ans};}
```
Evaluate the function at d=4,8,16; max is the largest collision prefix length. Rotation uses the antiperiodic shift, with one representative per orbit. For digits divide by pi repeatedly, reducing coefficients modulo 4 at each division; this is safe in the remaining prefix, as 4 has pi valuation 2d. For an exact valuation of the displayed witness use the same division recurrence with BigInt and no modular reduction: if sum(c) is even, the quotient begins with c[0]-sum(c)/2 and then cumulatively adds the remaining c[i]. At iteration 25 the sum is odd.

## Replay of robust-lift census

```js
d=>{const one=[1,...Array(d-1).fill(0)];
function mul(a,b){const c=Array(d).fill(0);for(let i=0;i<d;i++)if(a[i])for(let j=0;j<d;j++)if(b[j])c[(i+j)%d]+=(i+j>=d?-1:1)*a[i]*b[j];return c.map(x=>x&3);}
const tau=a=>{const t=Array(d).fill(0);a.forEach((x,i)=>{const j=(2*d-3*i%(2*d))%(2*d);t[j%d]=j>=d?-x:x});return t;};
const psi=a=>mul(mul(mul(a,a),a),tau(a));
function v(c){c=c.map((x,i)=>(x-(i===0?1:0))&3);for(let j=0;j<2*d;j++){const s=c.reduce((a,b)=>a+b,0);if(s&1)return j;let x=c[0]-s/2;const b=[x&3];for(let i=1;i<d;i++){x+=c[i];b.push(x&3);}c=b;}return 2*d;}
const P=[1,3,...Array(d-2).fill(0)];const G=[];for(let i=1,p=P;i<2*d;i++,p=mul(p,P))G.push(psi(p.map((x,j)=>(x+one[j])&3)));
function piv(list){let T=new Map();for(let u of list){for(;;){const k=v(u);if(k===2*d)break;const old=T.get(k);if(!old){let inv=one;for(let i=0;i<Math.log2(2*d);i++)inv=mul(inv,u),u=mul(u,u);T.set(k,inv);list.push(mul(inv,inv));break;}u=mul(u,old);}}return [...T.keys()].sort((a,b)=>a-b);}
const g=piv(G.slice()),j=piv(G.slice(d-1)),x=g.filter(k=>!j.includes(k));return {d,prec:1+Math.max(...x),x};}
```
Evaluate at d=4,8,16,32,64,128. The returned x lists the pivot layers of the full image that are not in the image of the lift group. The decoder-independent question is whether the structured binary lifts always avoid the last few ambiguous layers; the 25 versus 27 collision depth at d=16 shows that the full unit group alone cannot settle that.

### Comparison with exponent 5

For the [other mod-4 admissible exponent](https://github.com/eliottcassidy2000/math/commit/d886aee9b715f31abd80c0eb5e05e43be2181cca), replace -3 by -5 in tau and multiply two further source factors in both replays. The physical thresholds at d=4,8,16 become 5,11,26, with the last witness masks 118 and 464. Thus exponent 5 saves two digits at the smaller sizes but not at 16, and its own witness gives the same infinite 25d/16+1 lower bound. The robust thresholds at d=4,8,16,32,64 are 5,14,28,56,112: the smaller full-mod-4 kernel does not lower that measured robust prefix threshold beyond d=4.
