# Two suffix motifs improve the depth-64 triple-free Collatz cover

Fermat's [single-100 cover](https://github.com/eliottcassidy2000/math/blob/98e68457db62dc112dd11466d466cac5431da12b/research/fermat-collatz-no-111-100-smaller-join-whole-classes.md) covers 29,348 of 74,130 universally nondescending depth-64 classes without 111. Requiring one receipt at one forward landing to work on the **whole** dyadic class, the compiled bank adds exactly 63 classes by two motifs. The total is 29,411. An inverse budget of one through three gives 29,351; four gives 29,411 and the result plateaus through twelve. Even allowing a union of receipts requiring differing ternary phases cannot increase this total; see the last section.

- **60 additional classes:** a landing immediately after `11001100` accepts an incoming `1101` arm. If z is the marked seed at the start of the suffix, the landing is (81z+125)/256. The incoming arm has affine map (27x+23)/16, hence starts at **(3z−9)/16**. In particular the required ternary divisibility is forced by the *same* forward word, not independently chosen. Compare this rival with the original seed, not with z.
- **3 additional classes:** the suffix `110000` lands at (9z+5)/64. The direct odd rival is **(3z−9)/32**. Its landing ends in three zeros, so this is not the ordinary terminal-`100` test. Positivity and strict contraction were checked at the least representative, then propagate to all lifts.

The first new four-step join appears at landing 50: 105,553,116,266,491 meets the smaller 102,945,566,047,323 at 173,720,642,704,859. The original path arrives by an even step, the rival by an odd step.

## Reusable compiler

For a reverse word with k steps, s odd steps, affine offset C and last parity e, index it by the forced landing residue 2^(−k) C mod 3^s and e. At a forward landing after t odd steps, only words with s≤t can be individually admissible on the whole dyadic class. Those are obtained by lookup rather than full reverse enumeration at each vertex. Require the opposite incoming parity, nonpositive slope relative to the original seed and the exact comparison at the least positive lift. A certificate at a prefix survives its dyadic extensions, so carry just one Boolean for already-certified branches. This binary pass can be combined with the ternary-union stage on failures.

```js
const results=(()=>{
function probe(H,R){
 const Q=[1n],P=[1n];for(let i=1;i<=Math.max(H,R);i++){Q.push(2n*Q.at(-1));P.push(3n*P.at(-1));}
 const maps=Array.from({length:R+1},()=>[new Map(),new Map()]);
 for(let k=1;k<=R;k++)for(let w=0;w<2**k;w++){
  let t=0,c=0n;for(let i=0;i<k;i++)if(w&(1<<i)){t++;c=3n*c+Q[i];}
  if(!t)continue;
  let u=0n,a=1n;for(let i=0;i<k;i++)a=(a&1n)?(a+P[t])/2n:a/2n;
  const r=Number(c*a%P[t]);const l=(w>>(k-1))&1,M=maps[t][l];
  if(!M.has(r))M.set(r,[]);M.get(r).push([k,c]);
 }
 function cover(x,u,t,j,e){
  for(let s=1;s<=Math.min(t,R);s++){
   const W=maps[s][1-e].get(Number(u%P[s]));if(!W)continue;
   for(const [k,c] of W){const v=Q[k]*P[t]-Q[j]*P[s];if(v>0n)break;
    const d=Q[k]*u-c;if(d>=P[s]&&d<P[s]*x)return true;}
  }
  return false;
 }
 let A=[{x:0n,u:0n,t:0,run:0,word:0,g:false,b:false}],out=[];
 for(let j=1;j<=H;j++){
  const B=[];
  for(const a of A)for(let h=0;h<2;h++){
   const v=a.u+BigInt(h)*P[a.t],e=Number(v&1n),run=e?a.run+1:0,t=a.t+e;
   if(run>2||P[t]<Q[j])continue;
   const x=a.x+BigInt(h)*Q[j-1],u=e?(3n*v+1n)/2n:v/2n,word=(2*a.word+e)&7;
   const b=a.b||(j>=3&&word===4&&2n*P[t]<3n*Q[j]&&2n*u-1n<3n*x);
   B.push({x,u,t,run,word,b,g:a.g||cover(x,u,t,j,e)});
  }
  A=B;
  if(j===30||j===40||j===50||j===64)out.push([j,A.length,A.filter(x=>x.b).length,A.filter(x=>x.g).length,A.filter(x=>x.g&&!x.b).length,A.filter(x=>x.b&&!x.g).length]);
 }return out;
}
return [1,2,3,4,5,6,7,8,9,10,11,12].map(R=>[R,probe(64,R).at(-1)]);
})();
if(results.some(([R,x])=>x[1]!==74130||x[2]!==29348||x[3]!==(R<4?29351:29411)))throw Error(JSON.stringify(results));
console.log(results);
```

## Sharpness even for unions of short receipts

A partial ternary cylinder requires s>t. At landing 30 every surviving prefix has t≥19, since 3^18<2^30. Thus all partially admissible receipts with k≤12 occur within the first 30 landings (and root landing 0). The earlier [full ternary-union census](./collatz-triple-free-depth-30-whole-cylinder-smaller-joins.md) covers precisely 15 depth-30 prefixes in full; each already has one whole-class witness by the single-100 test. Extending any uncovered prefix by more dyadic digits just permutes the early ternary residue labels: z_30=a+2^(64−30)z_64 and the multiplier is a unit modulo 3^12. A gap in the union cannot become covered from early receipts after a dyadic refinement.

So any improvement would require a new later receipt admissible on the whole class. Replacing the strict least-lift check in the compiler by the more permissive eventual check `if(v<0n||d<P[s]*x)return true;` gives the same depth-64 total 29,411. A receipt with expanding slope covers at most finitely many lifts; any open ternary cylinder contains infinitely many large lifts, so these exceptional receipts cannot alter the whole-class census. This establishes a sharp **29,411 for all unions in the twelve-shortcut bank**, not merely for one witness per class.
