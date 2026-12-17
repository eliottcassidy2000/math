# Eight intercepts are necessary and sufficient to certify the quartic alias switch

For the [four-conflict alias switch](https://github.com/eliottcassidy2000/math/commit/deb4b6d11e381fd53c96c1d680450f42717969fa), how many intercepts must a fixed test inspect to recognize the full downset of admissible markings? The exact answer is **eight**. One optimal test is b={86,88,92,94,146,148,152,154}.

There are twelve minimal illegal markings: eight owner conflicts (duplicate an owner and request its new offset), and four opposite requests. At any intercept at which an owner conflict is excluded, exactly one opposite request is also excluded, the pair containing that owner's requested offset. No intercept excludes two owner conflicts. Every owner conflict is realized as globally illegal, so any fixed complete test needs at least eight intercepts. Choosing any witness for each owner excludes all four opposite requests for free. To show sufficiency, the replay also checks that all 81 legal maximal markings pass every intercept. Thus checking the twelve minimal obstructions is enough to recover the same admissible family on all 16 binary variables.

In core order 0,2,6,8,30,32,36,38, the numbers of intercepts witnessing each respective owner conflict (out of 2145 representative phases) are 15,15,15,15,15,15,15,15. They are disjoint sets. Thus there are exactly 15⁸ optimum phase banks modulo 2145, disregarding ordering.

```js
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13];
const mod=(x,p)=>(x%p+p)%p;
const V=P.map(p=>new Set(Array.from({length:p},(_,j)=>(j**4+3*j)%p)));
const bit=(s,L,Q)=>L.reduce((m,d,i)=>Q.some(p=>(s+d)%p===0)?m|1<<i:m,0);
const shifts=Array.from({length:15015},(_,s)=>s).filter(s=>bit(s,D,P)===255)
 .map(s=>[s,bit(s,D,P.slice(0,4))|(bit(s,N,P)<<8)]);
const tests=D.map((_,i)=>(1<<i)|(1<<(8+i)))
 .concat(D.slice(0,4).map((_,i)=>(1<<(8+i))|(1<<(12+i))));
const legal=Array.from({length:256},(_,e)=>e).filter(e=>!((e>>4)&e))
 .map(e=>(255^e)|(e<<8));
if(legal.length!==81)throw Error("legal pattern count");
const masks=[];
for(let b=0;b<2145;b++){
 const L=shifts.filter(([s])=>P.every((p,i)=>V[i].has(mod(s-b,p)))).map(x=>x[1]);
 const ok=f=>L.some(m=>(m&f)===f);
 if(!legal.every(ok))throw Error("legal marking");
 const h=tests.reduce((x,f,i)=>ok(f)?x:x|1<<i,0), owners=h&255;
 if(owners&&(owners&(owners-1)))throw Error("two simultaneous owner conflicts");
 if(owners&& h!==(owners|1<<(8+((31-Math.clz32(owners))%4))))throw Error("paired conflict");
 masks.push(h);
}
const B=[86,88,92,94,146,148,152,154];
if(B.reduce((m,b)=>m|masks[b],0)!==4095||
 D.map((_,i)=>masks.filter(m=>m>>i&1).length).join()!=="15,15,15,15,15,15,15,15")
 throw Error("certificate");
```

This is a read budget for recognizing the family of modular checkpoint palettes; it says nothing about the number of prime observations needed for Gilbreath's conjecture.
