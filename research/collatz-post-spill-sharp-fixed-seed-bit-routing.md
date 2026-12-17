# Sharp fixed seed-bit routing for the two retained spill guards

Fix rung k≥7 of the marked (32,32) family, and use the notation Z=9^k m, m≡1 mod 8 of the [two-branch spill cutoff](https://github.com/eliottcassidy2000/math/blob/66ea0fb36e969c2d475d50e24e6f57e8121fc02e/research/collatz-common-suffix-exact-post-spill-two-branch-cutoff.md). Bits below are zero-indexed bits of **m**, not of Z, the Pell exponent, or the suffix. The early/penultimate address is already held fixed as in that note, with a common suffix allowed to depend on the seed.

* If it is known only which residue branch is in play (Z≡1 versus 9 mod 16), the unique minimum bank for all three outcomes uses bits 4 through 9 on the first branch and 4 through 8 on the second. On the first branch the outcomes are: first spill only, also H, and also J. On the second they are: no second-spill guard, second-spill guard only, and also H. Thus the second decision class presupposes the first spill on branch one, but not the second spill on branch two.
* If the earlier square gate has **already been passed**, one further bit is sharp. First branch, after H qualifies: bit 5 always routes to J, and bit 6 is an alternative exactly for k≡0,1,2,7 mod 8. Second branch, after the second spill qualifies: bit 4 always routes to H, and bit 5 is an alternative exactly for k≡0,1,4,5 mod 8. No unlisted singleton works.
* In coordinates of Z these last singleton options do not depend on k: bits 5 or 6 for the first branch, bits 4 or 5 for the second. A one-bit projected label need not recover or substitute for the full carry.

Proof: The first list at the H gate is F={241,273,401,497,753,913,1009} mod1024; J additionally requires Z≡241 mod256. The second-spill list is G={105,217,233,281,361,473,489} mod512; H additionally requires Z≡105 mod128. Multiply each possible m mod1024 by 9^k, classify outcomes, and test whether each proposed set of physical bits separates every pair of distinct labels. Bit 3 is already known from the branch and k; higher bits cannot repair a collision because the obstruction lifts with both high parts equal. The period of the multiplier divides 128 modulo1024, so the replay proves every k. The [full-disk Pell calculation](https://github.com/eliottcassidy2000/math/blob/d9f68efc5334969a7cbf258a70c0607bd4e81e3e/research/collatz-fixed-rung-full-dyadic-seam-refinements-on-pell-rays.md) makes the low-bit comparison on genuine marked seed rays; the classification remains only a dyadic square-gate result, not integer square rivalry or descent.

~~~js
function keys(rows){let out=[],best=10;for(let s=0;s<128;s++){let wt=0;for(let i=s;i;i&=i-1)wt++;if(wt>best)continue;let m=new Map(),ok=true;for(const [a,b] of rows){const j=(a>>3)&s;if(m.has(j)&&m.get(j)!==b){ok=false;break;}m.set(j,b);}if(ok){if(wt<best){best=wt;out=[];}out.push(Array.from({length:7},(_,i)=>i+3).filter(i=>s&(1<<(i-3))));}}return out;}
const F=new Set([241,273,401,497,753,913,1009]);
const G=new Set([105,217,233,281,361,473,489]);
let p=1;
for(let k=0;k<128;k++){
 const A=[],B=[],C=[],D=[];
 for(let m=1;m<1024;m+=8){
  const z=p*m%1024;
  if(z%16===1){const v=F.has(z)?(z%256===241?2:1):0;A.push([m,v]);if(v)C.push([m,v]);}
  else {const v=G.has(z%512)?(z%128===105?2:1):0;B.push([m,v]);if(v)D.push([m,v]);}
 }
 const got=[A,B,C,D].map(keys);
 const want=[[[4,5,6,7,8,9]],[[4,5,6,7,8]],[[5]],[[4]]];
 if([0,1,2,7].includes(k%8))want[2].push([6]);
 if([0,1,4,5].includes(k%8))want[3].push([5]);
 if(JSON.stringify(got)!==JSON.stringify(want))throw Error("rung "+k);
 p=(9*p)%1024;
}
if(p!==1)throw Error("period");
~~~
