# Combining the phase and curvature repairs at width eleven

The [unit phase-bank frontier](https://github.com/eliottcassidy2000/math/blob/36a89f19d39707ce1caaaf8fc96083a926343601/research/euler-gilbreath-eleven-site-wheel-phase-budget.md) needs slope 6,930 with two phases. The [one-phase scale repair](https://github.com/eliottcassidy2000/math/blob/3efb691801d5f2b76a29320ca2b0f87a157e75dd/research/shannon-gilbreath-both-orientations-common-phase-minimum-scale.md) at c=3 needs slope 20,790. Combining the repairs gives slope **45** at c=3 with two phases, and this is the least possible drift for two phases even if any positive odd c<s is allowed.

Use every chart from the unit phase bank, replacing its offset by 2(si+e c b_i). At s=45,c=3 the odd phases 2,874,058,193 and 6,346,828,493 modulo 6,469,693,230 cover all twenty signed charts. The first covers the first six negative and first five positive bonds; the second covers the remaining four and five, respectively. This is a genuinely mixed-orientation bank: the phases separate left from right, not plus from minus. Dividing by 3 gives a shape with drift 15, so this also meets the strict global odd-dilation requirement.

## Lower bound and replay

If 3 does not divide s, an extreme seam has three same-color indices in one step-two run, exhausting residue classes modulo 3. If 3 does not divide c, modulo 3 separates the signs, so two phases means one whole phase per sign. Both full one-sign unions then force every odd prime at most 9 to divide s: at p≤9 the length-ten interval exhausts all residues if p does not divide s. In particular s≥105. If 3 divides c, below 45 only c=3,9,15,21,27,33,39 can be candidates. The following enumerates all small cases and verifies the bank directly. It checks every relevant prime because the joint union has at most 30 offsets.

```js
const P=[3,5,7,11,13,17,19,23,29], B=[];
for(const e of [-1,1])for(let j=1;j<10;j+=2)for(const u of [0,1]){
 const b=Array.from({length:11},(_,i)=>i<j?i%2:i>j?1-i%2:u);
 B.push({e,b});
}
const F=(1<<B.length)-1;
const m=(s,c,p,r)=>B.reduce((w,{e,b},k)=>
 w|((b.every((v,i)=>(r+2*(s*i+e*c*v))%p!==0))<<k),0);
for(let s=3;s<45;s+=3)for(let c=3;c<s;c+=6){
 let D=new Set([F]);
 for(const p of P){
  const W=Array.from({length:p},(_,r)=>m(s,c,p,r));
  D=new Set([...D].flatMap(a=>W.map(w=>a&w).filter(Boolean)));
 }
 const Z=[...D];
 if(Z.some(a=>Z.some(b=>(a|b)===F)))throw Error([s,c]);
}
for(const p of [2,...P]){
 if(m(45,3,p,2874058193)===0||m(45,3,p,6346828493)===0)throw Error(p);
}
const covers=r=>[2,...P].reduce((w,p)=>w&m(45,3,p,r),F);
if((covers(2874058193)|covers(6346828493))!==F)throw Error('bank');
```

This is local admissibility. As before, separate composite guards plus Dickson would realize the bank by actual consecutive primes; none is claimed here.
