# The canonical orbit recipe cannot close mixed Fermat rung 25

[Rung 25 is solved with 50 independently selected eight-slot packets](https://github.com/eliottcassidy2000/math/blob/f10e1285e473577b32973ae75d070fbc43715c90/research/fermat_phase_mixed_rung25_exact_packets_20261214.md). The older recipe does **not** suffice: no union of six complete rotation orbits and two step-eight packets reaches its 400 nonzero omissions. The failure is inherent to that form, not just an unlucky choice of complete orbits. This does not rule out six complete orbits plus sixteen arbitrary individual slots.

**Setup.** As in the [staircase and parity analysis](https://github.com/eliottcassidy2000/math/blob/61e5ea7389c5d18821693399aadfd60125f098ff/research/fermat_phase_mixed_staircase_secondary_lag_break_20261214.md), the large-prime omission target is distance 136677, with all small-prime slots kept and twelve large slots marked. If the bank omits 400 nonzero slots, every slot has the minimum lag-28 charge 20, so the inventory is exactly fourteen length-64 orbits. Six complete orbits supply 384 slots and cost 120 per lag-28 edge. The two remaining packets must charge exactly five per lag-28 start residue modulo eight. There are 32 unordered pairs of packets satisfying that equality.

Each full orbit has constant load in each lag. Of the 3,003 possible six-orbit selections, 821 avoid already breaking some capacity before adding packets. For each of those cores, add every allowed complementary packet pair disjoint from its full orbits. This yields 10,944 decks. **Zero** meets the full lag budget. The least sum of squared excesses on a single eight-start ledger is 9. For example full-orbit representatives 257,431,597,3641,4070,11701 and packets 13735,19699 attain that score.

**A shortcut toward the arbitrary-sixteen question.** For a saturated deck the lag-8 and lag-12 caps can be rounded to 170 and 215, by transport of parity from lag 28. With six whole orbits of lag loads f_8,f_12 already fixed, sixteen further slots must deliver a weighted bill at most 64[a(170−f_8)+b(215−f_12)] for any nonnegative a,b. The cheapest unsigned load among remaining orbit types bounds the bill below. With integer a,b from 0 through 12, only eight cores survive this necessary test for adding sixteen **arbitrary** slots. They all choose both 431 and 4070, exactly one of 3641 and 5187, and three of 257,597,11701,13735. No feasibility claim about arbitrary completions of those cores is made.

## Replay

```js
const p=274177,old=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026]);const sq=new Uint8Array(p);
for(let j=0;j<p;j++)sq[j*j%p]=1;
const R=Array.from(sq,(_,k)=>{const x=(k+2)%p;return sq[(x*x%p+p-2)%p]});
const C=Array.from({length:64},(_,j)=>{let x=524288%p;while(j--)x=4*x%p;return x});
const bit=k=>C.map(c=>R[c*k%p]);
function packet(k,step){
 let x=k;
 const M=[];do{M.push(x);for(let t=0;t<step;t++)x=4*x%p;}while(x!==k);
 return M;
}

const dk=[0];for(let h=1,q=4;h<=32;h++,q=4*q%p){let s=0;for(let x=0,z=0;x<p;x++,z=(z+q)%p)s+=R[x]^R[z];dk.push(s);}

const used=new Uint8Array(p),shorts=[];
for(let k=1;k<p;k++)if(!used[k]){
 const orbit=packet(k,1);if(orbit.length!==64)throw Error("orbit");
 for(const q of orbit)used[q]=1;
 const b=bit(k),W=dk.map((_,h)=>b.reduce((z,x,j)=>z+(x^b[(j+h)%64]),0)/(h===32?2:1));
 if(W[28]===20)shorts.push([k,W]);
}
const o={shorts};
if(shorts.length!==14||shorts.some(([k])=>packet(k,1).some(x=>old.has(x))))throw Error("inventory");

const reps=o.shorts.map(x=>x[0]), K=reps.map(k=>packet(k,1)), P=K.flatMap(R=>R.slice(0,8).map(k=>[reps[K.indexOf(R)],k,packet(k,8)]));
const W=P.map(([g,k,p])=>{const bs=p.map(bit);return Int16Array.from({length:256},(_,i)=>{const h=(i>>3)+1,j=i&7;return bs.reduce((z,b)=>z+(b[j]^b[(j+h)%64]),0);});});
const cap=Int16Array.from({length:256},(_,i)=>{const h=(i>>3)+1;return dk[h]+(h%4?1211:0)-136677;});
const pairs=[];for(let i=0;i<P.length;i++)for(let j=0;j<i;j++){
 if(Array.from({length:8},(_,t)=>W[i][216+t]+W[j][216+t]).some(x=>x!==5))continue;
 pairs.push([i,j,(1<<(i>>3))|(1<<(j>>3))]);
}
const tall=o.shorts.map(([,w])=>w.map((x,h)=>h===32?2*x:x));
let best=[Infinity],ok=null,n=0,final=0, count=0, over={};
for(let mask=0;mask<1<<14;mask++){
 const I=reps.map((_,i)=>i).filter(i=>mask>>i&1);if(I.length!==6)continue;
 const f=dk.map((_,h)=>I.reduce((z,i)=>z+tall[i][h],0));
 if(f.some((x,h)=>h&&x>cap[(h-1)*8]))continue;
 count++;
 for(const [i,j,mark] of pairs){if(mask&mark)continue;n++;
  let err=0, h0=0, u0=0;
  for(let u=0;u<256;u++){const d=f[(u>>3)+1]+W[i][u]+W[j][u]-cap[u];if(d>0){err+=d*d;h0=(u>>3)+1;u0=u&7;}}
  if(err<best[0])best=[err,I.map(k=>reps[k]),P[i][1],P[j][1],h0,u0];
  if(!err){ok=best;final++;}
  over[err]=(over[err]||0)+1;
 }
}

let cores=[];
for(let mask=0;mask<1<<14;mask++){
 const I=reps.map((_,i)=>i).filter(i=>mask>>i&1);if(I.length!==6)continue;
 const f=dk.map((_,h)=>I.reduce((z,i)=>z+tall[i][h],0));
 if(f.some((x,h)=>h&&x>cap[(h-1)*8]))continue;
 const rem=tall.filter((_,i)=>!(mask>>i&1));
 let ok=true;
 for(let a=0;a<=12&&ok;a++)for(let b=0;b<=12;b++)if(a||b){
   const need=16*Math.min(...rem.map(x=>a*x[8]+b*x[12]));
   if(need>64*(a*(170-f[8])+b*(215-f[12]))){ok=false;break;}
 }
 if(ok)cores.push(I.map(i=>reps[i]));
}
if(shorts.length!==14||pairs.length!==32||count!==821||n!==10944||final||best[0]!==9||cores.length!==8)throw Error("rung");

```

The [tournament flip archive](https://github.com/eliottcassidy2000/math/blob/19e340ec76dd35faba2fd1b85918712e1425ed04/05-knowledge/results/exact_tiling_s90df.out) keeps the named transition incidences that a quotient forgets; the same distinction separates whole rotations from coset packets here. The [Petersen parity probe](https://github.com/eliottcassidy2000/math/blob/c91e4278f24a1d1f0fe2f041749c638b78613778/research/petersen_switch_exact_anonymous_probe_distance.md) is another example where parity on named sites survives a symmetry reduction. The [runner archive](https://github.com/eliottcassidy2000/math/blob/6e30594478655195c2484f4354a77b19af293fec/07-reflections/leveraging-the-toolkit-an-exact-rational-covering-min-and-a-sharpened-wall-a-boxeph-S224.md) independently motivates moving from repeated approximate sampling to an exact finite candidate list. These are method analogies, not reductions between problems.
