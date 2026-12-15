# The width-sharp mod-seven Gilbreath tent has three eventual slopes

This carries the [scale-residue method for mod five](https://github.com/eliottcassidy2000/math/blob/52f5588b54dda9aa81c4d32a224a393ca96c7d61/research/gilbreath-mod-five-sharp-width-eventual-all-scale-span-law.md) to the 17-half-gap width-sharp tent for 7-torsion. The answer is different: **3 and 5 give two independent slope changes**. The least admissible span over all scales is **498**, attained only by a reflected pair at scale 3. These are admissible shapes, not observed primes.

## Exact finite setup

For the sharp-width tent the first magnitudes are a positive multiple of
```
0,1,2,3,4,5,6,7,7,6,5,4,3,2,1,0.
```
Integrating signed first magnitudes produces 2^14 translated shapes z with minimum zero. Actual half-gaps are m+s z_i for integers s,m≥1. The prime offsets are their doubled prefix sums, starting at zero, of which there are 18. Thus only odd primes 3,5,7,11,13,17 can obstruct admissibility. If q divides s, m=0 mod q is necessary and sufficient at that prime since otherwise the prefix sums are a full progression. If q does not divide s, infer the admissible m from the unit-scale wheel by multiplying by s mod q. Set W=255255, the product of all six primes. For a feasible shape the minimum shift m_w(s) is positive and at most W and depends only on s mod W.

The exact 16,384-word replay shows that the least sum T=sum z among all feasible shapes is the following:
```
scale                word      T      slope 2T
3 divides s          9558      39       78
3 not, 5 divides     1639      85      170
neither divides     12700      88      176
```
Only the displayed word has least T in each regime. This remains true regardless of whether s is divisible by 7, 11, 13, or 17. The eventual span at a given s is therefore 2sT + 34m_w(s). A uniform sufficient cutoff is 17(W−1)+1: an extra integer unit of shape sum then costs more than the largest possible shift saving. This cutoff is not asserted sharp.

The minimum without fixing s comes from words 6490 and 10585, reflections of one another, with m=3 and T=66. For word 6490 the offset set is
```
0,18,36,48,72,78,108,168,192,258,282,342,372,378,402,438,468,498.
```
At these offsets there are respectively 2,1,1,3,3,4 choices for the initial residue at 3,5,7,11,13,17; the parity choice is odd. Since the absolute shape-sum lower bound is 39, all s≥6 have span at least 2·6·39+34=502, and the replay only needs s=1,…,5. Dickson plus fresh CRT blockers would make this span occur infinitely often on actual consecutive primes; this is conditional.

## Replay (JavaScript)

The wheel masks are exact bitsets; a word's required divisibility set consists of precisely the primes with an empty unit-scale wheel. The 64 subset checks establish the global slope claims. The second loop examines five scales and caps each candidate vertical shift by the best span already found.

```js
const p=7,P=[3,5,7,11,13,17], W=P.reduce((a,b)=>a*b,1), inc=[0,...Array.from({length:p},(_,i)=>i+1),...Array.from({length:p},(_,i)=>p-i),0];
const all=[];for(let w=0;w<(1<<(2*p));w++){
 let z=[0],j=0;for(const x of inc)z.push(z.at(-1)+(x?((w>>j++&1)?x:-x):0));
 const mn=Math.min(...z);z=z.map(x=>x-mn);
 const masks=P.map(q=>{let allowed=0;for(let m=0;m<q;m++){let t=0,bits=1;for(let x of z){t=(t+2*(m+x))%q;bits|=1<<t;}if(bits!==(1<<q)-1)allowed|=1<<m;}return allowed;});
 all.push({w,z,T:z.reduce((a,b)=>a+b,0),masks,need:masks.reduce((a,b,i)=>a+(b===0?(1<<i):0),0)});
}
const rows=Array.from({length:64},(_,M)=>{
 let T=Infinity,L=[];for(const z of all)if((z.need&M)===z.need){if(z.T<T){T=z.T;L=[];}if(z.T===T)L.push(z.w);}return [M,T,L];});
const min=(a,s,cap=W)=>{const v=P.map((q,i)=>{const t=s%q;if(!t)return 1;let b=0;for(let k=0;k<q;k++)if((a.masks[i]>>k)&1)b|=1<<((k*t)%q);return b;});if(v.includes(0))return Infinity;let D=1;for(let i=0;i<P.length;i++)if(v[i]===1)D*=P[i];for(let x=D;x<=cap;x+=D)if(v.every((b,i)=>(b>>(x%P[i]))&1))return x;return Infinity;};
let best=Infinity,sol=[];for(let s=1;s<=5;s++)for(const z of all){
 if(2*s*z.T+34>best)continue;const m=min(z,s,Math.min(W,Math.floor((best-2*s*z.T)/34)));
 if(m===Infinity)continue;const span=2*s*z.T+34*m;if(span<best){best=span;sol=[];}if(span===best)sol.push([s,z.w,m,z.T,z.z]);}
if(W!==255255||Math.min(...all.map(z=>z.T))!==39||best!==498)throw Error("span");
for(const [M,T,L] of rows){
 const expected=M&1?[39,9558]:M&2?[85,1639]:[88,12700];
 if(T!==expected[0]||L.length!==1||L[0]!==expected[1])throw Error("slope");
}
if(sol.map(z=>z.slice(0,4).join()).join(";")!=="3,6490,3,66;3,10585,3,66")throw Error("minimizers");
```
