# Powers of three survive the 3·5·7·11 and 3·5·7·13 wheels at every sharp-tent width

For every integer q≥2 and every scale s=3^j with j≥1, a width-(2q+3) sharp tent has a signed shape and a translation such that all 2q+4 labels are coprime to 1155. We may simultaneously prescribe the first label to be s modulo 385 and either nonzero class modulo 3, and choose the initial half-gap to be a multiple of 1155. The same proof works for every scale divisible by 3 and coprime to 385. Replacing 11 by 13 gives the parallel statement modulo 1365, with entrance s modulo 455. These are separate tests: the sign word can differ, and we make no claim modulo 15015. The statement is about local admissibility, not consecutive primes.

The [all-width first-three-wheel proof](https://github.com/eliottcassidy2000/math/blob/fa6ecfef3cecdfd1ab3530b736f06bca08ddc7e0/research/gilbreath-sharp-tent-first-three-wheel-survival-for-scales-three-and-five.md) retains every entrance and permits a flexible translation. Here we retain one entrance, force the translation class, and add the 11-wheel. In particular, excluding base five by adjoining the 11-wheel to the first wheels does not give a corresponding base-three exclusion.

## Readout

A tent has unsigned height increments 0,1,…,q,q,…,1,0; the initial height is zero. Set each half-gap to m+s z, where z is the accumulated signed height. Modulo 3 every gap difference vanishes since both m and s are divisible by 3. Choose the entrance nonzero there. On the active modulus M=385 divide the label and half-gap by s. The normalized entrance becomes 1 and the normalized translation 0. A legal sign sequence in this finite system is also an integer sign sequence: lift the entrance by CRT and choose m a sufficiently large multiple of 1155 so all half-gaps are positive. There is no premise that these lifted labels are prime.

Let the state (z,t) be height and last label modulo M after the most recent half-gap. A signed step ±h changes it to (z′,t+2(m+z′)) with z′=z±h. Both the stored label and the new label must be units. Start after the first two gaps, both at height zero, and retain the forward set F_q for steps 1,…,q. The backward set B_q represents a legal continuation through q,…,1,0; its starting set B_0 keeps exactly the states whose final zero increment gives a unit label. For q increasing, B moves by preimages of the new step, not by forward transitions. The middle-state intersection joins forward and backward signs at one translation and entrance, so all four wheels use the same actual tape.

At parameters 415 and 800 the forward sets have 36,056 entries and the backward sets 59,464. The earlier sets are included in their later counterparts, and cardinality equality certifies equality as literal sets. At both widths their intersection has 22,146 entries. The next update depends only on q mod 385, and the replay checks nonempty intersections at every width 2 through 800. Periodicity now proves the infinite statement. The proof neither assumes independence of the wheels nor extrapolates a finite scan.

## Literal palindromic shapes in the tail

At a center state (z,t), choose the falling signs to reverse the rising heights. This makes the gap word palindromic. Each pair of reflected label positions has sum 2(t−m−z) modulo M, since the middle label pair spans the central half-gap m+z. Thus a zero reflected sum is exactly t=m+z. Once a rising path reaches this diagonal, the reflected path has unit labels automatically.

The same certified set comparison checks the diagonal on the 385-wheel for all q≥23, and on the 455-wheel for all q≥22. On the latter, the forward set recurs at 495 and 950 and has 264 diagonal states at both. The ordinary forward/backward test handles q=2,…,21 for 455. The special requirement of a zero reflected sum and a palindromic shape fails at some small q with the chosen entrance, so these are distinct conclusions.

```js
function run(M,u,m,L=3*M,mirror=false){
 const mod=x=>x<0?(x%M+M)%M:x%M,gcd=(a,b)=>b?gcd(b,a%b):a;
 const g=Uint8Array.from({length:M},(_,i)=>+(gcd(i,M)===1)),bad=[],summary=[];
 if(![u,u+2*m,u+4*m].every(x=>g[mod(x)]))return null;
 let F=new Uint8Array(M*M),B=new Uint8Array(M*M);
 F[mod(u+4*m)]=1;
 for(let z=0;z<M;z++)for(let t=0;t<M;t++)if(g[t]&&g[mod(t+2*(m+z))])B[M*z+t]=1;
 let f=new Uint8Array(M*M),b=new Uint8Array(M*M), zF,zB;
 for(let q=0;q<=L;q++){
  let fc=0,bc=0,hit=0,missF=0,missB=0;
  for(let k=0;k<M*M;k++){fc+=F[k];bc+=B[k];hit+=mirror?(F[k]&&k%M===mod(m+(k/M|0))):(F[k]&B[k]);
   if(zF&&q===L){missF+=zF[k]&&!F[k];missB+=zB[k]&&!B[k];}
  }
  if(!hit&&q>=2)bad.push(q);
  if(q===L-M||q===L){summary.push([q,fc,bc,hit,missF,missB]);if(q===L-M){zF=F.slice();zB=B.slice();}}
  if(q===L)break;
  const h=(q+1)%M;f.fill(0);b.fill(0);
  for(let z=0;z<M;z++){
   const a=mod(z-h),c=mod(z+h),df=mod(2*(m+z)),da=mod(2*(m+a)),dc=mod(2*(m+c));
   for(let t=0;t<M;t++){const k=z*M+t;if(F[k]){
     const ta=mod(t+da),tc=mod(t+dc);
     if(g[ta])f[a*M+ta]=1;if(g[tc])f[c*M+tc]=1;
   }
   if(B[k]){const t0=mod(t-df);if(g[t0])b[a*M+t0]=b[c*M+t0]=1;}}
  }
  [F,f]=[f,F];[B,b]=[b,B];
 }
 return {M,u,m,bad,summary};
}
const v=run(385,1,0,800);
if(v.bad.length||String(v.summary)!=="415,36056,59464,22146,0,0,800,36056,59464,22146,0,0")
 throw Error("joint four-wheel replay");
const a=run(385,1,0,800,true),c=run(455,1,0,950,true);
if(String(a.bad)!=="3,4,5,7,8,9,11,13,14,15,16,17,18,19,21,22"||
   String(a.summary)!=="415,36056,59464,224,0,0,800,36056,59464,224,0,0"||
   String(c.bad)!=="3,4,5,7,8,9,11,12,13,14,17,18,21"||
   String(c.summary)!=="495,52464,82766,264,0,0,950,52464,82766,264,0,0"||
   run(455,1,0,21).bad.length)throw Error("palindromic replay");
```
