# Characteristic 17: exact repair law for a cubic crossing two lanes

The [strided fixed-bank theorem](https://github.com/eliottcassidy2000/math/blob/3a25cbbc2a696a04b67c67f4e2fd8eae85a392d1/research/lonely-runner-strided-fixed-bank-exact-transfer.md) does not classify offsets that cross a lane. For characteristic 17 it is possible to classify all triples meeting exactly two lanes, at **every** dyadic length N=16h. The first two phases have a common lane, but the third phase walks around a cycle of lanes and picks up a carry. Exactly **24** physical translation classes repair at h=2, and exactly **12(h−1)+28** repair at h≥4, among the exactly-two-lane classes. For each individual cubic, the proof also counts all its failures at a named primitive root, jointly with singleton failure.

## Base register: repeat a phase, not just a bit

Use eight sign coefficients per lane and extend each short word by f_(i+8)=−f_i. Let T be the positive-index translation, (Tf)_i=f_(i+1). At short target 3 in F₁₇ (order 16), exactly 16 of the 256 short words are singleton-zero. They form a single free T-orbit, starting with the bitmask 22 (bit 1 means +). The exact base calculation below checks the following stronger identity: on this orbit, the product of three translated words has zero singleton **iff at least two of the three phase indices coincide modulo 8**. Indeed after a common translation and sign changes it is enough to check (0,a,d) for 1≤a<8, and the only failing d mod 8 are 0 and a. If two coincide, squaring cancels their two factors, up to sign. The identity holds at every primitive short root: multiplying the time coordinate by an odd unit permutes the signed positions, sends the singleton to its conjugate root test, and multiplies all phase displacements by an odd unit, preserving equality modulo 8. Thus the 8 phase classes and two independent signs per lane are exact coordinates on the singleton-zero orbit at a named root.

At a long target ζ of order 16h, the powers 1,ζ,…,ζ^(h−1) are a basis over the short field (see [the exact singleton lift](https://github.com/eliottcassidy2000/math/blob/068758a351e65ed47dbeb55b007065cc1c00a1b0/research/lonely-runner-dyadic-singleton-stable-loss-distribution.md)). Therefore long singleton failure forces every short lane to be a singleton-zero word at the same short root. Write its phase modulo 8 as φ_j, 0≤j<h.

## Winding law

Translate a triple meeting exactly two lanes so it has offsets (0, ah, bh+s), with 1≤a≤7, 0≤b≤7 and 0<s<h. Set g=gcd(h,s) and L=h/g. In output lane j, the three short phases are

    φ_j,   φ_j + a,   φ_(j+s mod h) + b + floor((j+s)/h)      mod 8.

The first two are distinct. By the base register the long cubic fails iff the third matches one of the first two **in every lane**. Assign e_j=0 or 1 according to which phase it matches. On any cycle of j↦j+s, the total carry is s/g: sum the ordinary integer equations j+s=j_next+h·carry. Consequently the exact closure criterion for a cycle is

    a k ≡ L b + s/g (mod 8),    0 ≤ k ≤ L,

where k counts e_j=1 on that cycle. Conversely choose those k positions and any seed phase, and solve successively around the cycle. The congruence is precisely what makes the last edge agree. Signs can then be chosen independently, because changing one lane's sign cannot affect a zero test. If C is the sum of binom(L,k) over eligible k, the exact number of sign words failing both singleton and cubic at a named root is

    2^h (8 C)^g.

Thus repair is uniform over masks and primitive targets iff C=0. There are 16^h singleton-bad words at a named root; the expression counts failures inside that set, not failures of the cubic alone.

## Counting the good physical cubics

Because h is dyadic, L is even and s/g is odd. If a is even closure is impossible: this gives three universally good strided-edge lengths, regardless of b and s. If a is odd and L≥8, some k in [0,L] always works. For L=2 only k=1 can close, so six of the eight b values repair. For L=4 only k=1 or 3 can close. The residues a and 3a are odd and lie in opposite classes modulo 4; exactly one is eligible for a given s/g. Of the eight b values, four then repair. There is one s with L=2 and two with L=4 when h≥4. Hence the count in normalized oriented coordinates is 48 at h=2, and 24(h−1)+56 at h≥4. Divide by two: the unique pair in the same lane gives the only two choices for the anchored zero. No genuine triple has a nontrivial translation stabilizer on the dyadic physical position ring, because such a stabilizer would have order dividing three.

In particular, offsets (2h,1) always suffice at h≥2. At longer clocks (h≥8), for offsets (ah,bh+1) the cubic instead fails somewhere for *every odd a*, however b is selected. Striding is sufficient but not necessary. The obstruction to a cross-lane read is not a bad coefficient in an individual lane: it is the named carry around a cycle.

As a reusable dictionary, taking an arithmetic phase quotient converts a physical shift into a cyclic graph with a signed closure condition, much as the [marked CRT clock](https://github.com/eliottcassidy2000/abstract-structures/blob/7d42e07d84b9afa21e0462851de0ed603779e952/abstract-concepts/self-reference-versus-named-arithmetic-clock.md) retains a marked boundary rather than assuming independent scalar reads. This result does not classify triples meeting three different lanes or give any continuous Lonely Runner witness.

## Exact replay

```js
const p=17,B=8,w=255,mod=(x,m)=>((x%m)+m)%m;
const V=[1,3,9,10,13,5,15,11];
const read=a=>mod(V.reduce((s,x,j)=>s+x*(a>>j&1?1:-1),0),17);
const rot=(x,k)=>{k=mod(k,16);let a=0;for(let i=0;i<8;i++){let j=(i+k)%16;a|=(((x>>(j%8)&1)^+(j>=8))<<i);}return a;};
let seed=0;while(read(seed))seed++;
const R=Array.from({length:16},(_,j)=>rot(seed,j));

if(seed!==22||new Set(R).size!==16||
 Array.from({length:256},(_,i)=>i).filter(i=>read(i)===0).length!==16||
 R.some(x=>read(x)))throw Error("short loss orbit");
for(let a=1;a<8;a++)for(let d=0;d<16;d++)
 if((read(seed^rot(seed,a)^R[d])===0)!==[0,a].includes(d%8))
  throw Error("phase rule");
const gcd=(a,b)=>b?gcd(b,a%b):a;
const bin=(n,k)=>{let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;};
function factor(h,a,b,s){
 const g=gcd(h,s),L=h/g;let sum=0n;
 for(let k=0;k<=L;k++)if(mod(k*a-L*b-s/g,8)===0)sum+=bin(L,k);
 return {g,L,sum};
}
for(const h of [2,4,8,16,32,64]){
 let good=0;
 for(let a=1;a<=7;a++)for(let b=0;b<8;b++)for(let s=1;s<h;s++){
  const {g,L,sum}=factor(h,a,b,s);
  if(!sum)good++;
  if(h<=4){
   let bad=0n;
   for(let x=0;x<8**h;x++){
    const phi=Array.from({length:h},(_,j)=>(x>>(3*j))&7);
    if(phi.every((r,j)=>read(R[r]^R[(r+a)%16]^R[(phi[(j+s)%h]+b+ +(j+s>=h))%16])===0))bad++;
   }
   if(bad!==(8n*sum)**BigInt(g))throw Error([h,a,b,s,bad]);
  }
 }
 if(good!==(h===2?48:24*(h-1)+56))throw Error([h,good]);
}
```
