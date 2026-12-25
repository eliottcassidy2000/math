# One-byte Collatz quotient guard, including both witness coordinates

This extends [the fixed-depth guard proposal](https://app.slack.com/archives/C0CR5PHT4LR/p1798189868616409) and the earlier one-trit transport fold. It compiles the guard, not the forward survivor mass.

For a primitive endpoint r let C_j(r mod 3^j) be the least duration of j primitive quotient steps to r. For depth at least R the guard uses D_R(r)=min over 1≤j≤R of 2^{C_j(r)}/3^j. If j wins and C=C_j, store the pair (j,C), not a floating approximation. Then the shorter-depth inequality at forward depth k is the single exact comparison 40·2^C·3^{k-j} ≤ 39·2^E, in addition to the forward slope cutoff.

## Why the whole pair fits

For one inverse step with clock e+2h, e∈{1,2}, write t=L^h(r), where L(r)=4r+1. The inverse predecessor is (2^e t−1)/3. Since L adds 1 modulo 3, from r=0,1,2 mod 3 one may choose respectively (e,h)=(2,1),(2,0),(1,0), costing 4,2,1. Thus C_1≤4 and recursively C_j≤4j. Each step costs at least one. Any minimizing (j,C) for the envelope therefore has j≤C and 3·2^C≤16·3^j, because the j=1 competitor is always available. Enumerate this bounded set lexicographically and use its index as the byte. There are 103 pairs at R=14, 115 at R=15 and 246 at R=24, all with room for a zero sentinel. So the 15-trit table requires exactly 14,348,907 bytes plus the tiny decode tables, and no per-residue duration lookup after compilation. This bound does not claim an R=24 full table fits in memory.

## Compilation and replay

On the cycle v=3r+1, multiplying v by 4 corresponds to L on r. This is a single cycle mod 3^(j+1), because the order of 4 is 3^j (binomial induction on v3(4^(3^a)−1)=a+1). At target t the strip-free candidate is 2+C_(j−1)((4t−1)/3) when t=1 mod3, 1+C_(j−1)((2t−1)/3) when t=2 mod3, and infinity otherwise. Taking h steps around the phase cycle adds 2h. A backward min-plus sweep with 2j+1 extra warmup positions suffices since a minimal duration is at most 4j, and an offset exceeding 2j already costs more. Independently compare every entry directly through j=7. On reaching row j compare to the lifted envelope from row j−1 and encode the winning pair; ratios at distinct depths cannot tie.

At R=15 this verified sweep counts 132,680 out of 14,348,907 residues where j=15 wins, or about 0.925%. These are *unweighted guard entries*. The number of visited states actually rejected depends on the reachable distribution and the integer cost cutoff. This is not a measured improvement in the .448695% carrier bound.

```json
{"codes":115,"states":[{"j":14,"M":4782969,"highestCost":33,"hist":[0,2409324,802997,534711,268125,198004,113337,92137,86989,60240,54860,38820,35370,41782,46273]},{"j":15,"M":14348907,"highestCost":34,"hist":[0,7200752,2408991,1589597,799950,594012,336236,276411,253912,177404,164580,111273,106110,104453,92546,132680]}]}
```

```js
function run(K){
const pow3=Array.from({length:K+2},(_,i)=>3**i);
const offset=[0,1], js=[0], cs=[0];
for(let j=1;j<=K;j++){let top=j;while(3*2**(top+1)<=16*pow3[j])top++;offset[j]=js.length;for(let c=j;c<=top;c++){js.push(j);cs.push(c);}}
if(js.length>256)throw "not a byte";
let prev=new Uint8Array([0]), bank=new Uint8Array([0]), states=[];
for(let j=1;j<=K;j++){
 const M=pow3[j],m=pow3[j-1], N=3*M, n4=N%4;
 const C=new Uint8Array(M), D=new Uint8Array(M);
 let v=1, future=4*j+4;
 for(let i=M+2*j;i>=0;i--){
  const r=(v-1)/3, t=r%3;
  let d=4*j+4;
  if(t===1)d=2+prev[((4*r-1)/3)%m];
  if(t===2)d=1+prev[((2*r-1)/3)%m];
  future=Math.min(future+2,d);
  if(i<M){
   if(future>4*j)throw "duration bound";
   C[r]=future;
   let old=bank[r%m];
   if(!old||2**(future-cs[old])<pow3[j-js[old]]){
    old=offset[j]+future-j;
    if(js[old]!==j||cs[old]!==future)throw "pair out of range";
   }
   D[r]=old;
  }
  const a=((4-v%4)*n4)%4;
  v=(v+a*N)/4;
 }
 // The reverse cycle started at i=M+2j, so r positions are cyclically rotated, which does not change the sweep.
 if(j<=7)for(let r=0;r<M;r++){
  let t=r,best=Infinity;
  for(let h=0;h<=2*j;h++){
    for(let e=1;e<=2;e++)if((2**e*t-1)%3===0)
      best=Math.min(best,e+2*h+prev[((2**e*t-1)/3)%m]);
    t=(4*t+1)%M;
  }
  if(best!==C[r])throw "direct lag check disagrees";
 }
 prev=C;bank=D;
 if(j>=K-1){
  let hist=Array(j+1).fill(0), max=0;
  for(let r=0;r<M;r++){hist[js[D[r]]]++;max=Math.max(max,C[r]);}
  states.push({j,M,highestCost:max,hist});
 }
}
return {codes:js.length-1,states};
}
console.log(JSON.stringify(run(15)));
```
