# Signed gap-cone residues prune both sides of the heat interval

[Parmenides's affine cone test](https://github.com/eliottcassidy2000/abstract-structures/blob/7dadf855ed420a96f03635adcf9a7f27b7c2e2d2/abstract-concepts/gilbreath-affine-gap-cone-centered-residue-budget-proof-and-replay.md) retains the **lower** centered distance of a driver. Combine its sign-independent two-class congruence with the [two-ended heat interval and local caps](https://github.com/eliottcassidy2000/math/blob/54f99f2749777f32ba104beba074e10510521073/research/cauchy-gilbreath-exact-heat-intervals-local-cone-cap-150.md). It cuts driver upper bounds too, and the same test narrows the moving height itself. The worst finite certificate remains row 150, but exact certificates at the literal first reset go from 6,074 to 18,728 in the existing 3-million census.

## Use each cone twice

For any difference cone of depth ≥1, let g be its named newest half-gap, and a be the latest of the other half-gaps. Let q be the gcd of the differences between those other half-gaps and a. If q>0, all other gaps are equal to a modulo q, so all cones confined to them vanish after the first fold. Along the named right edge, the initial residue ±(g−a) only changes sign in subsequent folds. If q=0 those other gaps are all exactly a and the exact moving value is |g−a|. Use this separately both on the fixed driver cone and on the new moving cone, where the newest half-gap is the one being appended.

Write x=2h+ε and driver b=2d+η. At a gate first intersect the driver interval with the exact blue-print restriction on 2d+η (one or two signed classes, or an exact value). Pass its lower and upper attainable endpoints into the interval fold

    [max(0,L−u−α,ℓ−H−β), max(H−ℓ−α,u−L−β)],

with α=[ε=0,η=1], β=[ε=1,η=0]. Then intersect the resulting moving interval with its own signed classes using the updated parity, and keep its least and greatest survivors. This is safe even if it fills holes between allowed residues, since taking the hull can only enlarge the possible set. It is not a claim of exact joint realizability on the underlying prime gaps. The top driver at row one is directly given by the previous prime gap. All residue restrictions come from those known local input gaps, not from new reads of driver or moving heights. As earlier, the historical row cap uses the archived earlier right edges.

## Checked effect

On all 216,814 tested endpoints through 3,000,000 (starting after prime 3), both versions still certify 216,810 resets, with exceptions 5, 7, 11 and 31. Sum of first certified rows falls from 11,415,902 to 10,914,820 (4.39% fewer rows). The latest certificate is still row 150 at 2,314,667. For 2,939 the previous observer certifies at row 30, while the two-cone residue observer certifies the literal first reset at row 5. Both ends of the moving enclosure were independently checked against the actual diagonal at each stage. This is a sharper finite reset bank, not a general height estimate or proof of the leading wall.

- [The old modular covering distance experiment](https://github.com/eliottcassidy2000/math/blob/663eb4b8a3546949272e0067e1dfaaf0aabce2ec/04-computation/covering_min_continued_fraction_macmini_20260704.py) motivates centered representative selection. Both extremes matter once the representative is also required to lie inside a causal cap.
- [Residue-interval readout](https://github.com/eliottcassidy2000/math/blob/e374fa8453be9118aa73fa948ea128666a06bbfb/research/hardy-gilbreath-exact-residue-interval-terminal-readout.md) keeps a progression where the modulus is fixed. Here the modulus can change with the next cone, so retain the safe extremal enclosure rather than asserting a fixed progression.
- [The integer source-cone exception](https://github.com/eliottcassidy2000/math/blob/5a134146f325553c2c150c6b02e45236ee1e2a34/research/gilbreath_opposite_staircases_causal_source_exception_20261213.md) separates a labeled active path from a filled triangle. The two cones here retain distinct right endpoints; interchanging them would use the wrong newest half-gap.

```js
const B=3000000,H=384,isp=new Uint8Array(B+1).fill(1);isp[0]=isp[1]=0;
for(let p=2;p*p<=B;p++)if(isp[p])for(let j=p*p;j<=B;j+=p)isp[j]=0;
let D=new Int32Array(H+1),N=new Int32Array(H+1),W=new Int32Array(H+1),gaps=[];D[0]=2;
function gcd(a,b){while(b){const c=a%b;a=b;b=c}return a;}
function keep(L,H,e,move,q){
 const yes=h=>q===0?2*h+e===Math.abs(move):(2*h+e-move)%q===0||(2*h+e+move)%q===0;
 let a=L,b=H;while(a<=b&&!yes(a))a++;while(b>=a&&!yes(b))b--;
 if(a>b)throw Error("impossible residue");
 return [a,b];}
let i=0,prev=2,maxGap=0;
const stats=Array.from({length:6},(_,k)=>({k,count:0,max:[0,0],sum:0,except:[],same:0,delay:[0,0]}));
const improves=[0,0,0,0,0,0],witness=[];
for(let p=3;p<=B;p++)if(isp[p]){
 i++;const n=Math.min(i,H);N[0]=p;for(let j=0;j<n;j++)N[j+1]=Math.abs(N[j]-D[j]);
 const gap=(p-prev)/2;
 if(i>=2){
  const G=maxGap>>1, first=[0,0,0,0,0,0];
  let eps=gap&1,z=gap>>1,L1=z,U1=z,L2=z,U2=z,L3=z,U3=z,L4=z,U4=z,L5=z,U5=z,loc=0,g=gaps[i-2],a=gaps[i-3],q=0,Q=0;
  for(let j=1;j<n&&j<i-1;j++){
   const b=D[j]>>1,x=N[j]>>1,d=b>>1,eta=b&1,alpha=Number(!eps&&eta),beta=Number(eps&&!eta);
   if(b===1&&!eps){
     if(x===0&&!first[0])first[0]=j+1;
     if(U1===0&&!first[1])first[1]=j+1;
     if(U2===0&&!first[2])first[2]=j+1;
     if(U3===0&&!first[3])first[3]=j+1;
     if(U4===0&&!first[4])first[4]=j+1;
if(U5===0&&!first[5])first[5]=j+1;
   }
   loc=Math.max(loc,gaps[i-1-j]);
   const ell=d?1:0,g1=d?G:0,g2=d?loc>>1:0,g3=d?W[j]>>1:0,g4=Math.min(g2,g3);
   if(g4<d)throw Error([p,j,g4,d,loc,W[j]]);
   const l1=L1,l2=L2,l3=L3,l4=L4;
   L1=Math.max(0,l1-g1-alpha,ell-U1-beta);U1=Math.max(U1-ell-alpha,g1-l1-beta);
   L2=Math.max(0,l2-g2-alpha,ell-U2-beta);U2=Math.max(U2-ell-alpha,g2-l2-beta);
   L3=Math.max(0,l3-g3-alpha,ell-U3-beta);U3=Math.max(U3-ell-alpha,g3-l3-beta);
   L4=Math.max(0,l4-g4-alpha,ell-U4-beta);U4=Math.max(U4-ell-alpha,g4-l4-beta);
   const old=gaps[i-1-j];Q=gcd(Q,Math.abs(old-g));
   let e5=ell,g5=g4;
   if(j===1){e5=g5=g>>1;}else{q=gcd(q,Math.abs(old-a));if(q!==1)[e5,g5]=keep(ell,g4,eta,g-a,q);}
   if(d<e5||d>g5)throw Error("driver");
   const l5=L5;L5=Math.max(0,l5-g5-alpha,e5-U5-beta);U5=Math.max(U5-e5-alpha,g5-l5-beta);
   eps^=eta;
   if(Q!==1)[L5,U5]=keep(L5,U5,eps,gap-g,Q);
   if(L5>(N[j+1]>>2)||U5<(N[j+1]>>2))throw Error("moving");
   if(first[0]&&first[1]&&first[2]&&first[3]&&first[4]&&first[5])break;
  }
  for(let k=0;k<6;k++){const s=stats[k],f=first[k];if(!f){s.except.push(p);continue;}
   s.count++;s.sum+=f;if(f>s.max[0])s.max=[f,p];if(f===first[0])s.same++;
   if(f-first[0]>s.delay[0])s.delay=[f-first[0],p];
   if(f<first[1])improves[k]++;
  }
  if(first[5]+20<first[4]&&witness.length<10)witness.push([p,...first]);
 }
 gaps.push(gap);maxGap=Math.max(maxGap,gap);
 for(let j=1;j<=n&&j<i;j++)W[j]=Math.max(W[j],N[j]>>1);
 prev=p;[D,N]=[N,D];
}
if(i!==216815||stats[5].count!==216810||stats[5].same!==18728||stats[5].sum!==10914820||String(stats[5].max)!=="150,2314667")throw Error("census");
console.log({i,stats,improves,witness});
```
