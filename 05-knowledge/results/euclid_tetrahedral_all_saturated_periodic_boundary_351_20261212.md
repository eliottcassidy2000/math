# The optimal boundary over all saturated periodic cutoff-eight tag clocks is 351

For fixed nonnegative short tags in the zero-slack cutoff-eight model, use a periodic background of starts of maximal possible density 1/30, permitting deletion of all starts that conflict with the pure core. Then **351 is the exact smallest eventual uniform additive constant in B/D=30r+O(1)**. The only optimum, apart from common-period repetition and tag reordering, is the [two-phase bank](https://github.com/eliottcassidy2000/math/commit/c942b44b6ef31edf889410bc3309053b9c4055d9) with tags (1,19,50) and residues 20,35 modulo 60. This allows arbitrary periodic lengths and nonprimitive tag triples. It does not optimize patterns with isolated defects in the periodic packing, or nonperiodic starting sets with finite boundary changes.

## Boundary functional and finite tag cutoff

Let c be the largest short tag, and let 0≤s_1<...<s_m<30m be the starts of the chosen periodic background modulo its period 30m (say a multiple of the least period). Let K count the nonnegative starts in this pattern whose half-height addresses intersect the pure core. Beyond all skipped starts the rank of the r-th surviving start in the original list is r+K. Thus the exact eventual worst-parity additive term is
\[
 3c+1+30K+\max_{1\le i\le m}(s_i-30i).
\]
Since s_1≥0, this is at least 3c−29. Therefore no competitor to 351 can have c>126. The same functional is unchanged if the period representation is repeated. When r is sufficiently large the pure-core maximum 7c no longer affects the objective.

## Enumerating every saturated clock for each triple

For primitive tags use [Shannon's fixed-tag characterization](https://github.com/eliottcassidy2000/math/blob/cd3b3b1d2c96987e203e3daf3aaac4e06be36269/05-knowledge/results/shannon_tetrahedral_fixed_tags_minimal_cyclic_clock_20261212.md), based on the saturation classifications of Shannon and Riemann. Try the 24 permutations of the three tags and zero, subtracting the new fourth entry, and denote the reoriented tags by A,B,C_0. Put C=2A+B+C_0 and g=gcd(A,C). The admissibility test is g>0, 5 divides g, 6 divides C/g, and t≡2d mod3 for d=g/5 and t=−B(A/g)^(-1) mod6. The unit A/g is its own inverse modulo 6.

Every clock in that orientation is described by a d-periodic binary seam word, with its weight parity prescribed by t−2d mod6. Read every one of these words, not just minimal-period words. With cumulative shift b_j=2j+3Σ_{i<j}epsilon_i from the seam word, the d starts modulo 30d are 5Bj+A b_j; an arbitrary common translation comes from choosing a phase. To see why these lists are exact, an entire physical layer projects to one residue modulo gcd(6A,C)=6g=30d, and the kernel identifies layers whose indices differ by d. The seam criterion preserves precisely these identifications. The verifier checks disjointness directly for each primitive pattern as a control.

If the original tags have a common divisor G, the address sets of different start cosets mod G never meet. Each coset is a normalized primitive packing after division by G. Since the global density already achieves the upper bound, each coset individually must have density 1/30 in its normalized coordinates. In the tag range only G=2 or 3 passes the literal pure-core injectivity test, and no G=3 triple has a viable primitive clock. For G=2 choose the two phases independently, lift both normalized patterns to their common period, scale by two, and put them in the even and odd cosets respectively. Count pure collisions only after this union, so the odd coset incurs none.

## Results and exact replay

In the primitive census 634 sorted triples admit saturated schedules; there are 2,536 oriented cases with d in {1,2,4,5}. Including seams and translations leads to 313,920 boundary evaluations. The optimum is 351, from (1,19,50) only, in equivalent period-60 representations. The nonprimitive census has 3,536 pure-injective G=2 triples and 46 G=3 triples. Eight G=2 triples admit saturated normalized schedules; 23,400 pairs of coset clocks were tested, with best 482. The uniform boundary optimum is therefore 351 even when the period and gcd are unrestricted within this chart.

```js
function run(limit=126){
 const T=[],H=[];for(let i=0;i<=7;i++)for(let j=0;i+j<=7;j++)for(let k=0;i+j+k<=7;k++){T.push([i,j,k]);if(i+j+k<=3)H.push([i,j,k]);}
 const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a), perms=(L)=>!L.length?[[]]:L.flatMap((x,i)=>perms(L.slice(0,i).concat(L.slice(i+1))).map(q=>[x,...q]));
 const P=perms([0,1,2,3]),mod=(x,m)=>(x%m+m)%m;
 let tags=0,orients=0,dcts={},nonp=0,best=351,opts=[],patterns=0,checked=0;
 for(let c=3;c<=limit&&3*c-29<=best;c++)for(let b=2;b<c;b++)for(let a=1;a<b;a++){
   if(new Set(T.map(z=>a*z[0]+b*z[1]+c*z[2])).size!==120)continue;
   if(gcd(gcd(a,b),c)!==1){nonp++;continue;}
   const W=[a,b,c,0];let had=false;
   for(const [i,j,k,l] of P){const A=W[i]-W[l],B=W[j]-W[l],C=2*A+B+W[k]-W[l],g=gcd(A,C);
     if(!g||g%5||C/g%6)continue;
     const d=g/5,t=mod(-B*(A/g),6);
     if(mod(t-2*d,3))continue;
     dcts[d]=(dcts[d]??0)+1;
     orients++;had=true;
     const period=30*d, hi=T.map(z=>a*z[0]+b*z[1]+c*z[2]), lo=H.map(z=>a*z[0]+b*z[1]+c*z[2]), F=Array.from({length:period},()=>new Set());
     for(const x of hi)for(const y of lo)if(x>=y)F[(x-y)%period].add(x-y);
     const need=mod(t-2*d,6)/3;
     for(let w=0;w<2**d;w++){
       let v=0,par=0, L=[];
       for(let j=0;j<d;j++){L.push(mod(5*B*j+A*v,period));const bit=w>>j&1;par^=bit;v+=2+3*bit;}
       if(par!==need)continue; patterns++;
       if(new Set(L.flatMap(y=>lo.map(x=>mod(x+y,period)))).size!==20*d)throw Error("periodic packing");
       for(let h=0;h<period;h++){
          const R=L.map(x=>mod(x+h,period)).sort((x,y)=>x-y),k=R.reduce((s,x)=>s+F[x].size,0);
          const z=3*c+1+30*k+Math.max(...R.map((x,i)=>x-30*(i+1)));checked++;
          if(z<best){best=z;opts=[];}
          if(z===best){let o={tags:[a,b,c],R,period,forbidden:R.flatMap(x=>[...F[x]]).sort((x,y)=>x-y)};if(!opts.some(x=>JSON.stringify(x)===JSON.stringify(o)))opts.push(o);}
       }
     }
   }
   if(had)tags++;
 }
 return {tags,orients,dcts,nonp,best,opts,patterns,checked};
}
function nonprimitive(){
 const T=[],H=[];for(let i=0;i<=7;i++)for(let j=0;i+j<=7;j++)for(let k=0;i+j+k<=7;k++){T.push([i,j,k]);if(i+j+k<=3)H.push([i,j,k]);}
 const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a),perms=(L)=>!L.length?[[]]:L.flatMap((x,i)=>perms(L.slice(0,i).concat(L.slice(i+1))).map(q=>[x,...q])); 
 const P=perms([0,1,2,3]),mod=(x,m)=>(x%m+m)%m,counts={},extra=[];
 let tags=0,tried=0,best=Infinity,opts=[];
 for(let c=3;c<=126;c++)for(let b=2;b<c;b++)for(let a=1;a<b;a++){
  const G=gcd(gcd(a,b),c);if(G===1)continue;
  const hi=T.map(z=>a*z[0]+b*z[1]+c*z[2]),lo=H.map(z=>a*z[0]+b*z[1]+c*z[2]);if(new Set(hi).size!==120)continue;
  counts[G]=(counts[G]??0)+1;
  const W=[a/G,b/G,c/G,0], patterns=new Map();
  for(const [i,j,k,l] of P){const A=W[i]-W[l],B=W[j]-W[l],C=2*A+B+W[k]-W[l],g=gcd(A,C);if(!g||g%5||C/g%6)continue;
   const d=g/5,t=mod(-B*(A/g),6),q=30*d;if(mod(t-2*d,3))continue;
   for(let w=0;w<2**d;w++){
     let v=0,par=0,L=[];
     for(let i=0;i<d;i++){L.push(mod(5*B*i+A*v,q));const s=w>>i&1;par^=s;v+=2+3*s;}
     if(par!==mod(t-2*d,6)/3)continue;
     for(let h=0;h<q;h++){const R=L.map(x=>mod(x+h,q)).sort((x,y)=>x-y);patterns.set([q,...R].join(),{q,R});}
   }
  }
  if(!patterns.size)continue;tags++;if(G!==2)throw Error("more cosets");
  let memo=new Map();
  for(const w0 of patterns.values())for(const w1 of patterns.values()){
   const q=w0.q*w1.q/gcd(w0.q,w1.q),period=G*q;
   if(!memo.has(period)){const F=Array.from({length:period},()=>new Set());for(const x of hi)for(const y of lo)if(x>=y)F[(x-y)%period].add(x-y);memo.set(period,F);}
   const F=memo.get(period),L=[];
   for(const [j,{q:v,R}] of [w0,w1].entries())for(let h=0;h<q;h+=v)for(const x of R)L.push(G*(h+x)+j);
   L.sort((x,y)=>x-y);const k=L.reduce((s,x)=>s+F[x].size,0),score=3*c+1+30*k+Math.max(...L.map((x,i)=>x-30*(i+1)));
   tried++;if(score<best){best=score;opts=[];}if(score===best)opts.push({a,b,c,L,period,k});
  }
 }
 return {counts,tags,tried,best,opts};
}
const primitive=run(), imprimitive=nonprimitive();
if(primitive.best!==351||primitive.tags!==634||primitive.opts.length!==1||imprimitive.best!==482||imprimitive.tags!==8) throw Error('boundary certificate');
console.log({primitive,imprimitive});
```
