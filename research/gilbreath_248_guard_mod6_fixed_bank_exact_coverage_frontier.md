# Exact coverage of fixed mod-six banks for the 248-gap guard

On the [source envelope](https://github.com/eliottcassidy2000/math/blob/12fc27b4227dedf90da38d60351ba219e3588aa3/research/gilbreath_248_guard_modulus_six_certifies_without_exact_pins.md), use defects `(a,b,c,d,e,f)` with range sizes `(2,2,7,6,7,2)`. The projected failure predicate is
`f=1 or (a=b=1) or (c>=5 and d=5 and e=6)`.
A bank certifies a tuple when its output is shared by no failing tuple. Unlike the [two-reference-check census](https://github.com/eliottcassidy2000/math/blob/c197a86c1359d4b969b9a78891e0a8265e3f81f8/research/fermat-gilbreath-248-mod6-certifier-classification.md), individual rows need not certify the reference by themselves.

**Optimal fixed coverage with one, two, three, four mod-six probes is 294, 735, 840, 864 out of 2352.** Arbitrarily many modulus-six probes still cannot exceed 864 (even adaptive). There are 876 genuinely safe projected tuples. Adaptive budgets for reaching that ceiling are not claimed.

## Witnesses
Use `a+3d+f` for one probe; its zero fibre has size 294. For two probes use `a+b+3f,d`. Accept when the first reply belongs to {0,1} and d≠5. For three append e, admitting also d=5 and e≠0 mod 6. For four append c, admitting additionally d=5,e=0 mod 6 and c not in {0,5} mod 6. Centered raw contiguous weights can realize all these forms by assigning positive multiples of six to omitted sites. The counts are projected tuples, not frequencies of actual primes.

## Proof of exact upper bounds by two kernels
Put U=(Z/6)^3 for the deep coordinates (c,d,e). Their residues range over all of U; counts have weight 2 on c=0 and independently on e=0. The potential deep failure residues are D={(0,5,0),(5,5,0)}. The other bits have five bad patterns (f=1 or a=b=1) and three good patterns. A bank restricts on U to a map L with kernel H. CRT decomposes H into subspaces H₂ and H₃, with 16 and 28 possibilities, respectively.

If an outside-bit pattern shares its coset modulo image L with a bad pattern then every one of its outputs is contaminated: the latter pattern allows all deep inputs. On each of the surviving good outside patterns at most 294−wt(D+H) deep tuples can pass, since its own deep failures occupy all cosets of H that meet D. This bound is jointly attainable for a given L by choosing the three outside columns in a CRT-linear complement to image L. Then any surviving good patterns with the same coset have equal offsets, so their deep bad outputs agree.

For m reads the complement has dimensions r=m−3+dim H₂ and s=m−3+dim H₃. For choices of complement columns A,B,F, the bad offsets are A+B,F,A+F,B+F,A+B+F, while the good offsets are 0,A,B (counting all three patterns even if offsets coincide). The replay computes the maximum # good offsets absent from the bad list and multiplies by 294−wt(D+H), then maximizes over H. If the complement has at least six elements it can keep all three: use a binary coordinate for F and a ternary coordinate for A+B, or use three independent binary coordinates, or two independent ternary coordinates. The replay only enumerates the smaller complements.

Finally all modulo-six queries factor through the full residue tuple, even with feedback. The dangerous deep residue set D has total weight six, so only 3(294−6)=864 tuples are certifiable. In particular c=0 versus c=6 and e=0 versus e=6 explain the missing twelve; repeated measurements cannot lift a coordinate.

## Exact finite replay
```js
const result=(()=>{
const xyz=Array.from({length:216},(_,j)=>[j%6,Math.floor(j/6)%6,Math.floor(j/36)]), enc=([x,y,z])=>x+6*y+36*z;
const weights=xyz.map(([x,y,z])=>(x===0?2:1)*(z===0?2:1));
const groups=q=>{const v=Array.from({length:q**3},(_,i)=>[i%q,Math.floor(i/q)%q,Math.floor(i/q**2)]),en=x=>x[0]+q*x[1]+q*q*x[2];let list=[[0]],s=new Set(["0"]);for(const a of list)for(const x of v){const b=[...new Set(a.flatMap(j=>Array.from({length:q},(_,i)=>en(v[j].map((d,k)=>(d+i*x[k])%q)))))].sort((a,b)=>a-b);let k=b.join();if(!s.has(k)){s.add(k);list.push(b)}}return list.map(a=>a.map(j=>v[j]))};
const C=new Map;const cnt=(r,s)=>{if(r<0||s<0)return 0;const key=r+','+s;if(C.has(key))return C.get(key);const n=2**r*3**s;if(n>=6)return 3;
const add=(x,y)=>{let z=(x^y)&((1<<r)-1),a=x>>r,b=y>>r;for(let j=0;j<s;j++){z+=((a+b)%3)*(1<<r)*3**j;a=Math.floor(a/3);b=Math.floor(b/3)}return z};
let best=0;outer:for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let f=0;f<n;f++){const ab=add(a,b),bad=[ab,f,add(a,f),add(b,f),add(ab,f)];const score=[0,a,b].filter(x=>!bad.includes(x)).length;if(score>best)best=score;if(best===3)break outer}C.set(key,best);return best};
const best=Array(5).fill(0), witness=[];
for(const h2 of groups(2))for(const h3 of groups(3)){
const N=h2.length*h3.length, prot=new Set();
for(const u of h2)for(const v of h3)for(const c of [0,5])prot.add(enc([c,5,0].map((x,k)=>(x+3*u[k]+4*v[k])%6)));
const inner=294-[...prot].reduce((a,i)=>a+weights[i],0);
for(let m=1;m<=4;m++){const r=m-3+Math.log2(h2.length),s=m-3+Math.round(Math.log(h3.length)/Math.log(3));const score=inner*cnt(r,s);if(score>best[m]){best[m]=score;witness[m]={h2,h3,r,s,inner}}}
}
return {best,witness}
})();
if(result.best.join()!=="0,294,735,840,864")throw Error("coverage");
console.log(result.best);
```
