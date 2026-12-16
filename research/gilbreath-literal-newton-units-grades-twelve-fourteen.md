# Literal +1 Newton payment at optimal support, grades twelve through fourteen

Extend [Littlewood's grades 5–11](https://github.com/eliottcassidy2000/math/blob/ecbc7a8960a9ef04ff30e8059e11272f03d55e6d/research/littlewood-gilbreath-literal-newton-units-optimal-support-grades-five-eleven.md), with the same five reflected quartic seeds and the same centered two-mask arithmetic join. The new three grades have exact optimal support **4,096, 8,192, 16,384**, respectively, even when the payment must be literally +1. The certified spans have 106, 170 and 275 digits. These are existence certificates on unrestricted frozen addresses, not practical aperture or placement results.

The search keeps eight distinct shortest candidates at each level of this particular beam (not a global minimization). Sorting by span before evaluating the next jet avoids computing expensive high-precision jets for discarded candidates. For verification there is no need to rerun that search: the certificates share a **40-node** recipe below. An s-node selects a reflected quartic seed, an r-node reflects and corrects the leading sign, and a j-node shifts the second parent before taking the difference. Every j-node retains physically distinct addresses.

Optimality is exactly the [signed-specialization lower bound](https://github.com/eliottcassidy2000/math/blob/2b52dbb219fcd881e9ac5e4ff7482166557025d0/research/gilbreath-odd-newton-payment-sharp-parity-support.md): writing P(z)=(z−1)^r Q(z), payment one gives Q(1)=1, hence Q(−1) odd and |P(−1)|≥2^r. At most one unit of this absolute value can come from each distinct flipped address. The [phase histogram atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/18ed0480624dbff5df5236edf77691a628bcf817/concepts/marked-integral-lattice/dyadic-phase-histogram-popcount-law.md) generalizes the projection; the [named seam dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/named-seams-resolutions-and-neutral-guard-fibers.md) explains why the jet arithmetic alone cannot replace the distinct-address test.

```js
const S=[
[[12,72,74,156],[13,55,89,155]],[[12,48,84,134],[25,35,89,133]],
[[36,54,72,76],[35,59,65,79]],[[36,60,90,120],[43,67,77,123]],
[[56,84,132,138],[47,101,115,145]]];
const nodes=[["s",2],["s",4],["j",0,1,"-65"],["r",2],["s",3],["j",4,1,"-21"],["j",3,5,"-10747894"],["r",6],["r",5],["j",2,8,"10747896"],["r",9],["j",7,10,"-550641336"],["r",11],["j",6,9,"550641336"],["r",13],["j",12,14,"-5918236363270393"],["r",15],["j",11,13,"5918236363270393"],["r",17],["j",16,18,"-3259239445838170642275961"],["r",19],["j",15,17,"3259239445838170642275961"],["r",21],["j",20,22,"-19288949404964758496928720063647956128121"],["r",23],["j",19,21,"19288949404964758496928720063647956128121"],["r",25],["j",24,26,"-62867304769437850908773242506224074853944734458026021134253140601"],["r",27],["j",23,25,"62867304769437850908773242506224074853944734458026021134253140601"],["r",29],["j",28,30,"-1212644260924186358157145109506657958921808966832355298727237176333948071745411716824346655897582351185401"],["r",31],["j",27,29,"1212644260924186358157145109506657958921808966832355298727237176333948071745411716824346655897582351185401"],["r",33],["j",32,34,"-76235676328430538773281742797868523152308048525260242513194227898787020688588543645117860746581485243654091460179082161901235249836637271935902126963880969507662264870841"],["r",35],["j",31,33,"76235676328430538773281742797868523152308048525260242513194227898787020688588543645117860746581485243654091460179082161901235249836637271935902126963880969507662264870841"],["r",37],["j",36,38,"-92446755377345139719746641956433995399620671282396720047013750554078351377977698293894127653505528954943757486720459949961722200635745982979851101615574321273727091873868401398981054627539944527626094696149497193394608794847795051093243334159136016149262800344806252782443001"]];
const roots=[[12,31,"1212644260924186358157145109506657958921871834137124736578145949595743245225230423314972853738772127389997"],[13,35,"76235676328430538773281742797868523152308048525260242513194227899999664949512730003275005856088143202575963294316206898479381199432380517161132550278853823246434392260838"],[14,39,"92446755377345139719746641956433995399620671282396720047013750554078351377977698293894127653505528954943833722396788380500495482378543851503003409664099581516240286101768401063930567357543219533482182839352073156688925001746274432292675714676297148699541654168052687174703839"]];
const cmp=(a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0;
function norm(P){P.sort(cmp);const x=P[0][0];return P.map(([j,s])=>[j-x,s]);}
const A=nodes.map(()=>null);
for(let v=0;v<nodes.length;v++){
 const [op,i,j,d]=nodes[v];let k,P;
 if(op==="s"){
  const [a,b]=S[i];k=4;P=[...a.flatMap(x=>[[-BigInt(x),1],[BigInt(x),1]]),
                            ...b.flatMap(x=>[[-BigInt(x),-1],[BigInt(x),-1]])];
 } else if(op==="r"){
  const [r,Q]=A[i];k=r;P=Q.map(([x,s])=>[-x,(-1)**r*s]);
 } else{
  const [r,Q]=A[i],[t,R]=A[j];if(r!==t)throw Error("grade mismatch");
  const D=BigInt(d);k=r+1;P=[...Q.map(([x,s])=>[x,-s]),...R.map(([x,s])=>[x+D,s])];
 }
 P=norm(P);if(P.length!==2**k || P.some(([x],i)=>i&&x===P[i-1][0]))throw Error("physical collision");
 A[v]=[k,P];
}
for(const [r,v,span] of roots){
 const [k,P]=A[v];if(r!==k||String(P.at(-1)[0])!==span)throw Error("span");
 const J=Array(r+1).fill(0n);
 for(const [x,s] of P){
  let w=1n;for(let h=0;h<=r;h++){J[h]+=BigInt(s)*w;w=w*(x-BigInt(h))/BigInt(h+1);}
 }
 if(J[r]!==1n||J.slice(0,r).some(Boolean))throw Error("Newton jet");
 console.log({r,flips:P.length,spanDigits:span.length});
}
```

Compare the [three-slab pitch result](https://github.com/eliottcassidy2000/math/blob/9565fd508f78a1b22409a93482f2dc0f1feb3128/research/gilbreath-three-slab-cubic-interval-two-spacing-transitions.md): exact support, accessible width, and consecutive target coverage are three separate constraints. The certificates here bound just the first at the three new grades.
