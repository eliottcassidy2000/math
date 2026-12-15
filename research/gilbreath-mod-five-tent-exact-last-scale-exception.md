# Exact last exception to the sharp-width mod-five tent scale law

[Shannon's eventual scale law](https://github.com/eliottcassidy2000/math/blob/52f5588b54dda9aa81c4d32a224a393ca96c7d61/research/gilbreath-mod-five-sharp-width-eventual-all-scale-span-law.md) has **exactly 50 exceptional positive scales** and first holds permanently at **s=16,017**, not merely by the sufficient bound 195,195. Nine sign words suffice for the exact minimum at every positive scale, including the base words 87 and 155. The underlying [1024-word tent filter](https://github.com/eliottcassidy2000/math/blob/173887dae8742b45813cc5c68f849f4e273dc859/research/gilbreath-mod-five-sharp-width-all-scales-span.md) remains the source for possible shapes; we do not assume primes occur.

## Finite reduction

Translate each shape z to minimum zero, write T_w=sum(z), and m_w(r) for the minimal positive vertical shift allowed by the five prime wheels at residue r mod W=15015. If p divides s, m must be 0 mod p (the unshifted offsets are then an arithmetic progression with step 2m mod p that has 14 terms). If p does not divide s, the allowed m are s times the allowed unit-scale m residues. Their CRT combination always has a representative at most W when feasible.

On a fixed residue the score of word w is the affine function 2s T_w+26m_w(r). Let a be 87 or 155 according to the established regime. It is the unique feasible word with least slope. For any competitor b the strict improvement condition is precisely
```
s(T_b−T_a) < 13(m_a(r)−m_b(r)).
```
Thus all possible exceptions in that residue are in its initial segment s≤13(m_a(r)−1). This bounds the combined census by a complete, deterministic loop, not by extrapolating from a large initial sample. Infeasible templates are discarded, and ties with the base do not count as exceptions.

## Full exception list

Each row gives one minimizing non-base word on the indicated scales. Elsewhere take the base word and its exact minimum wheel shift.
```
83: 7, 91
170: 21, 273
171: 9, 18, 33, 45, 99, 117, 198, 231, 234, 429, 495, 585, 1287, 2574, 3003, 6435
211: 14, 154, 182, 2002
808: 1, 11, 13, 143
812: 19, 25, 77, 112, 121, 209, 247, 275, 325, 847, 1001, 1232, 1456, 1573, 2717, 3575, 11011, 16016
936: 5, 55, 65, 715
```
At s=16,016, base word 87 has T=31 and m=12,012. Word 812 has T=38 and m=3,003. Their spans are 1,305,304 and 1,295,294, respectively. The divisibility s=16·7·11·13 makes this a shift-versus-slope competition on a sparse CRT slice, not a new small shape.

The least admissible span is also **conditionally** the least span attainable at arbitrarily large starting primes, if Dickson's conjecture holds. One uses the minimal admissible offsets without dilating them: choose a separate fresh prime larger than the span for each missing offset, use CRT to cover all missing offsets, and apply Dickson to the 14 target forms. This conditional step says nothing about the first prime occurrence.

## Exact replay (JavaScript)

```js
const P=[3,5,7,11,13], inc=[0,1,2,3,4,5,5,4,3,2,1,0], W=15015, offsets=[];
function g(z,p,m){let t=0,bits=1;for(const v of z){t=(t+2*(m+v))%p;bits|=1<<t;}return bits!==(1<<p)-1;}
for(let w=0;w<1024;w++){let z=[0],i=0;for(const t of inc)z.push(z.at(-1)+(t?((w>>i++&1)?t:-t):0));const mn=Math.min(...z);z=z.map(v=>v-mn);const masks=P.map(p=>Array.from({length:p},(_,m)=>g(z,p,m)).reduce((a,b,k)=>a+(b?(1<<k):0),0));offsets.push({w,z,T:z.reduce((a,b)=>a+b,0),masks});}
const opt=(a,s,cap=Infinity)=>{const v=P.map((p,j)=>{const t=s%p;if(!t)return 1;let mask=0;for(let k=0;k<p;k++)if((a.masks[j]>>k)&1)mask|=1<<((k*t)%p);return mask;});if(v.some(x=>!x))return Infinity;let d=1;for(let j=0;j<P.length;j++)if(v[j]===1)d*=P[j];for(let m=d;m<=Math.min(W,cap);m+=d)if(P.every((p,j)=>(v[j]>>(m%p))&1))return m;return Infinity;};
const target=s=>offsets[s%3?87:155], detail={};let last=0;
for(let r=1;r<=W;r++){
 const a=target(r),m=opt(a,r);
 if(!Number.isFinite(m))throw Error("base wheel");
 for(let s=r;s<=13*(m-1);s+=W){
  let winner=a.w, span=2*s*a.T+26*m;
  for(const b of offsets){
   if(b.w===a.w||2*s*b.T+26>=span)continue;
   const mb=opt(b,r,Math.floor((span-1-2*s*b.T)/26));
   if(!Number.isFinite(mb))continue;
   if(b.T<=a.T)throw Error("base not unique least feasible shape");
   span=2*s*b.T+26*mb;winner=b.w;
  }
  if(winner!==a.w){(detail[winner]??=[]).push(s);last=Math.max(last,s);}
 }
}
for(const a of Object.values(detail))a.sort((x,y)=>x-y);
if(last!==16016||Object.values(detail).flat().length!==50)throw Error("frontier");
if([opt(offsets[87],16016),opt(offsets[812],16016)].join()!=="12012,3003")throw Error("last wheel");
console.log(detail);
```
