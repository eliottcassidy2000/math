# Independent wheel optima do not glue, even on a consecutive-prime reference tape

**Proved:** a two-span example on consecutive primes whose independent mod-3 optima give a finite radius while the correct common-wheel inverse is infinite. The amount of overcount can grow linearly in the number of spans in the synthetic wheel model. Neither statement proves a wall failure, a theorem about prime occurrence, or a realization in Chan–Pak.

## Actual-prime reference, impossible wheel perturbation

Take the consecutive primes `13,17,19,23,29`, mark the fixed landmarks `13,19,29`, and use opposite signs for the two pairs of half-gaps: `(-,+)` on `(2,1)`, then `(+,-)` on `(2,3)`. If the perturbed centers are `u,v`, the sum of plus-group changes is `(17-u)/2 + (v-23)/2`. The signed sum is twice this. Work with the wheel prime 3 and permit any positive perturbed integer half-gaps.

At radius 1 each span separately spends 1: choose `u=15` in the first and `v=25` in the second. The first perturbed triple has residue support `{0,1}` and misses 2. The second has support `{1,2}` and misses 0. In the joint problem the fixed endpoints alone force the omission to be 0. There is no possible first center other than 17 once 15 is excluded, even at arbitrarily large radius. In the other span the admissible centers are 23 and 25, so the exact joint maximum is 1 (attained at radius 1). Thus the target 2 has independent radius 1 and joint radius infinity. This is a statement about a specific marked linear comparison on the reference primes, not a claim that the comparison is a Gilbreath wall failure.

## Even the full depth-two integer cone loses the mark

The original tuple `(13,17,19,23,29)` and the spurious independently optimized tuple `(13,15,19,25,29)` have first difference rows `(4,2,4,6)` and `(2,4,6,4)`, respectively. Both have second difference row `(2,2,2)`, hence their full deeper integer cones agree. The Rule 90 shadow explains the same collision: use labels `b=(p−1)/2 mod 2`; the two words are `00110` and `01100`. Their difference `01010` lies in the kernel of the adjacent XOR operator squared, since over F₂ the two-step stencil is `b_i+b_{i+2}`. The two editable center flips are individually visible in that depth-two profile, but cancel together. One depth-two bit is thus not a replacement for the common odd-wheel mark, and even the uncompressed depth-two absolute differences cannot recover it in this example. The prime reference word is genuine; the altered word is not.

## The quotient error can be extensive

In the synthetic model, concatenate r spans of full length 6 with markers starting at 7 and moving by 6. Give every span half-gaps `(2,1)`, so each center is either unchanged (residue 2 mod 3) or moved left by 2 (residue 0). Mark a spans with `(+,-)` and b with `(-,+)`, where a+b=r. For all radii k≥1, separate maximization pays b. With a common omission it pays `max(0,b-a)`: either all centers are unchanged (miss 0), or every center moves left (miss 2). Loss is `min(a,b)`. The long reference word is synthetic. [Hardy's alternating-gap bound and real six-prime example](https://github.com/eliottcassidy2000/math/blob/909800c14a1dfac6198d601267a6063f9994175b/research/hardy_decimal_mirror_100_gilbreath_alternating_gap_wheel_20261214.md) explain why repeating this alternating pattern cannot be transferred to arbitrarily long actual prime tapes.

## What to preserve

The exact gluing operation is to sum profiles *at the same omitted residue*, then maximize over residues. Dropping the residue before addition is an upper bound, not an inverse. This is a concrete boundary witness for [Euler's disjoint-span inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/e5d02f95b85a0b811a1383e113fcaa9912981fb4/cards/marked-ray-escape/gilbreath-symbolic-wheel-inverse-disjoint-spans.md) and [Ramanujan's two-slope sweep](https://github.com/eliottcassidy2000/math/blob/9b3757e4d413f2db1cabed7d07143fc603b85877/research/ramanujan_gilbreath_multi_span_symbolic_radius_envelopes.md), not a new claim on either algorithm. Independently implemented the heap sweep below, including a composite wheel and minimization over shared missed residues. It agrees with brute positive compositions on 768 instances (335 finite and 433 impossible), and with direct scans at 24,576 additional envelope addresses. Initial atlas: [four-interval chain](https://github.com/eliottcassidy2000/abstract-structures/blob/b1e756f00284332e3f672ea6adfce607aae5b766/cards/marked-ray-escape/gilbreath-wheel-chain-four-interval-state.md) says exactly what must agree at the landmarks. [The Pascal-star obstruction](https://github.com/eliottcassidy2000/math/blob/44d149122f528aec77f0183f4eaca3134b8bf80c/research/heraclitus_gilbreath_post_contact_pascal_star_smith_recovery_20261214.md) independently shows why invertibility of a reduced object does not prove preservation of a marked read. It is not used as an input to the prime-block proof.

Three historical transfers, not proof substitutes:
* [June's symbolic Lonely Runner forbidden arcs](https://github.com/eliottcassidy2000/math/blob/f9225a499f6304394ddace014fb5b18925eb45ce/01-canon/theorems/THM-577-symbolic-forbidden-arc-overlap-and-cap.md) align exact CRT offsets before measuring overlap, and note where pair-level formulas leave a higher-order remainder. Here the omitted label plays the alignment role. Measuring overlap alone would not recover a shared maximizer.
* [August's sparse Jacobian shift-root peeling](https://github.com/eliottcassidy2000/math/blob/f9225a499f6304394ddace014fb5b18925eb45ce/01-canon/theorems/THM-3692-ordinary-two-by-three-shift-root-peeling.md) detects surviving terminal singletons after cancellation. Fixing the anchors first likewise leaves a singleton middle choice in the first actual span; no Jacobian pairing or cancellation claim transfers.
* [November's Fermat/totient supplier transfer](https://github.com/eliottcassidy2000/math/blob/f9225a499f6304394ddace014fb5b18925eb45ce/05-knowledge/results/session219_fermat_totient_chanpak_20261107/totient/FERMAT_FIBER_TRANSFERS.md) remembers the supplier as well as the scalar fiber. The reusable dictionary is to keep the mark that controls compatibility, here a wheel omission rather than a supplier. No correspondence between totient and tournament fibers is used.

## Independent replay

```js

const mod=(x,m)=>(x%m+m)%m;
const crt=(x,a,ps)=>ps.every(p=>mod(x-a,p)!==0);
function states(d,s,x,ps,W,a,k) {
 let Q=[[0,0,0,0]];
 for(let j=0;j<d.length;j++){
  x+=2*d[j];const G=new Map,lo=Math.max(-k,1-d[j]);
  for(const y of Q)for(let b=0;b<W;b++){
   let l=lo+mod(b-lo,W),u=k-mod(k-b,W);
   if(l>u)continue;
   let z=y.slice(),i=s[j]>0?0:2;
   z[i]+=l;z[i+1]+=u;
   if(!crt(x+2*(z[0]+z[2]),a,ps))continue;
   const key=[z[0],z[2]].join(),g=G.get(key)||[];
   if(!g.some(v=>v[1]>=z[1]&&v[3]>=z[3]))
    G.set(key,g.filter(v=>v[1]<z[1]||v[3]<z[3]).concat([z]));
  }
  Q=[...G.values()].flat();
 }
 return Q.filter(z=>mod(z[0]+z[2],W)===0);
}
const value=([L,U,M,V])=>Math.max(L,-V)<=Math.min(U,-M)?Math.min(U,-M):-Infinity;

function env(rows,stop) {
 const E=new Map([[0,[]],[stop,[]]]),add=(t,e)=>{if(!E.has(t))E.set(t,[]);E.get(t).push(e);};
 let id=0;const live=[];
 const slopes=rows.length?[...new Set(rows[0].A.map(y=>y[1]))]:[];
 const heaps=slopes.map(()=>[]);
 function piece(a,b,C,F){
  if(a>=b)return;
  const i=id++,j=slopes.indexOf(F);add(a,[i,j,C,true]);add(b,[i,j,C,false]);
 }
 for(const {start,A} of rows){
  let [[c,f],[b,g]]=A.slice().sort((a,b)=>b[1]-a[1]);
  if(f===g)piece(start,stop,Math.min(b,c),f);
  else {const m=Math.max(start,Math.min(stop,Math.floor((b-c)/(f-g))+1));piece(start,m,c,f);piece(m,stop,b,g);}
 }
 const push=(H,z)=>{let i=H.length;H.push(z);while(i){let j=(i-1)>>1;if(H[j][0]>=H[i][0])break;[H[i],H[j]]=[H[j],H[i]];i=j;}};
 const pop=H=>{const z=H.pop();if(!H.length)return;H[0]=z;let i=0;for(;;){let j=2*i+1;if(j>=H.length)break;if(j+1<H.length&&H[j+1][0]>H[j][0])j++;if(H[i][0]>=H[j][0])break;[H[i],H[j]]=[H[j],H[i]];i=j;}};
 const pts=[...E.keys()].sort((a,b)=>a-b),out=[];
 for(let j=0;j+1<pts.length;j++){
  const a=pts[j],z=pts[j+1];
  for(const [i,h,c,on] of E.get(a)){live[i]=on;if(on)push(heaps[h],[c,i]);}
  const lines=[];
  for(let h=0;h<heaps.length;h++){const H=heaps[h];while(H.length&&!live[H[0][1]])pop(H);if(H.length)lines.push([H[0][0],slopes[h]]);}
  if(lines.length<2){out.push([a,z,lines[0]??[-Infinity,0]]);continue;}
  const [[c,f],[b,g]]=lines.sort((a,b)=>a[1]-b[1]);
  const m=Math.max(a,Math.min(z,Math.floor((c-b)/(g-f))+1));
  if(a<m)out.push([a,m,[c,f]]);
  if(m<z)out.push([m,z,[b,g]]);
 }
 return out;
}
function merge(envelopes,stop){
 const E=new Map;
 for(const env of envelopes)for(let i=0;i<env.length;i++){
  const [t,,line]=env[i],prior=i?env[i-1][2]:null;
  if(!E.has(t))E.set(t,[]);
  E.get(t).push([prior,line]);
 }
 const keys=[...E.keys()].sort((a,b)=>a-b);
 let count=0,c=0,f=0;const out=[];
 for(let i=0;i<keys.length;i++){
  const t=keys[i];
  for(const [prior,line] of E.get(t)){
   if(prior){if(prior[0]===-Infinity)count--;else{c-=prior[0];f-=prior[1];}}
   if(line[0]===-Infinity)count++;else{c+=line[0];f+=line[1];}
  }
  if(!count)out.push([t,keys[i+1]??stop,c,f]);
 }
 return out;
}

function inverse(B,x,ps,T) {
 const W=ps.reduce((p,q)=>p*q,1),S=B.flatMap(b=>b.d).reduce((p,q)=>p+q,0);
 const end=Math.ceil(S/W)+1,starts=[...new Set([0,end,...B.flatMap(b=>b.d).map(d=>Math.max(0,Math.ceil((d-W)/W)))])].sort((a,b)=>a-b);
 for(let h=0;h+1<starts.length;h++){
  const q=starts[h],k=W*(q+1)-1,stop=starts[h+1]-q;
  let best=Infinity;
  for(let a=0;a<W;a++){
   if(!crt(x,a,ps))continue;
   let y=x,R=[];
   for(const {d,s} of B){
    const u=W*s.filter(t=>t>0).length,v=W*s.filter(t=>t<0).length;
    const l=W*s.filter((t,i)=>t>0&&d[i]-1>k).length,m=W*s.filter((t,i)=>t<0&&d[i]-1>k).length;
    const rows=[];

    for(const [L,U,M,V] of states(d,s,y,ps,W,a,k)){
     let start=0;
     for(const [c,f] of [[L,-l],[-V,-v]])for(const [b,g] of [[U,u],[-M,m]])
      if(c>b)start=Math.max(start,f===g?Infinity:Math.ceil((c-b)/(g-f)));
     if(start>=stop)continue;
     rows.push({start,A:[[U,u],[-M,m]]});
    }
    R.push(env(rows,stop));y+=2*d.reduce((p,q)=>p+q,0);
   }
   for(const [a,b,c,f] of merge(R,stop)){
    const t=c+f*a>=T?a:f>0?Math.ceil((T-c)/f):Infinity;
    if(t<b){best=Math.min(best,q+t);break;}
   }
  }
  if(best<Infinity){
   let ans=Infinity;
   for(let b=0;b<W;b++){
    let k=best*W+b;
    if(opt(B,x,ps,k).joint>=T){ans=k;break;}
   }
   return ans;
  }
 }
 return Infinity;
}
function opt(B,x,ps,k){
 let W=ps.reduce((p,q)=>p*q,1),rows=[];
 for(const {d,s} of B){
  const S=d.reduce((p,q)=>p+q,0),ar=Array(W).fill(-Infinity);
  function rec(i,left,h){
   if(i===d.length){
    if(left)return;
    for(let a=0;a<W;a++)if(h.every(([p])=>crt(p,a,ps)))ar[a]=Math.max(ar[a],h.at(-1)[1]);
    return;
   }
   const [p,m]=h.at(-1);
   for(let y=Math.max(1,d[i]-k);y<=Math.min(left-(d.length-1-i),d[i]+k);y++)
    rec(i+1,left-y,h.concat([[p+2*y,m+(s[i]>0?y-d[i]:0)]]));
  }
  rec(0,S,[[x,0]]);rows.push(ar);x+=2*S;
 }
 return {rows,joint:Math.max(...Array.from({length:W},(_,a)=>rows.reduce((v,row)=>v+row[a],0))),wrong:rows.reduce((v,row)=>v+Math.max(...row),0)};
}
let seed=941;const rand=m=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>4)%m);
let bad=null,finite=0,infinite=0;
for(let i=0;i<768;i++){
 const B=Array.from({length:2+rand(2)},()=>{const d=Array.from({length:1+rand(3)},()=>1+rand(5));return {d,s:d.map(()=>rand(2)?1:-1)};});
 const ps=i%8===0?[3,5]:i%3===0?[5]:[3],x=2*rand(12)+1,T=rand(10)-3,S=B.flatMap(b=>b.d).reduce((p,q)=>p+q,0);
 let want=Infinity;
 for(let k=0;k<=S;k++){const r=opt(B,x,ps,k);if(!bad&&r.wrong>r.joint&&r.joint>-Infinity)bad={B,x,ps,k,...r};if(r.joint>=T){want=k;break;}}
 const got=inverse(B,x,ps,T);
 if(got!==want)throw Error(JSON.stringify({B,x,ps,T,want,got}));
 if(want===Infinity)infinite++;else finite++;
}
console.log(JSON.stringify({finite,infinite,bad}));
const anchored=[{d:[2,1],s:[1,-1]},{d:[2,1],s:[-1,1]}];
if(opt(anchored,7,[3],1).wrong!==1||inverse(anchored,7,[3],1)!==Infinity)throw Error("shared wheel example");
for(let i=0;i<512;i++){
 const A=Array.from({length:1+rand(30)},()=>({start:rand(36),A:[[rand(200)-100,3],[rand(200)-100,8]]}));
 const en=env(A,48);
 for(let t=0;t<48;t++){
  const [[,,[c,f]]]=en.filter(([a,b])=>a<=t&&t<b);
  const want=Math.max(...A.filter(r=>r.start<=t).map(r=>Math.min(...r.A.map(([c,f])=>c+f*t))));
  if(c+f*t!==want)throw Error("envelope replay");
 }
}
console.log("512 envelopes x 48 integer addresses; anchored counterexample verified");

const hard=[{d:[2,1],s:[-1,1]},{d:[2,3],s:[1,-1]}];
const hard1=opt(hard,13,[3],1);
if(hard1.joint!==1||hard1.wrong!==2||inverse(hard,13,[3],2)!==Infinity)
 throw Error("consecutive-prime witness");
```
