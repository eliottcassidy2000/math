# The main and satellite 248-gap verdicts cost four interval sums jointly

Combine the [main collar](https://github.com/eliottcassidy2000/math/blob/cd7c50b3f0c1846e02d6e9744b272ae57ea6f0a6/research/gilbreath_248_mixed_collar_two_interval_sums_and_exact_local_cooling.md) and [late satellite](https://github.com/eliottcassidy2000/math/blob/fa65f16d1df4bf136031961664005eec48dce165/research/gilbreath_248_satellite_collar_exact_two_depth_read.md). Use the actual depth-172 prime-derived panel at offsets 20–120 from the 248-gap endpoint. Toggle the union of both marked sets, 16 sites, jointly. The desired report is: cap four over the full panel at every depth 190–198, and over the satellite (initial offsets 90–120) at depths 174 and 175. It is not the vector of individual cone verdicts.

**Exactly four** raw contiguous interval sums are needed in the worst case, even adaptively. Four fixed sums on [44,44], [48,50], [95,108], [108,108] suffice. The first pair tells whether the early marks match (0,4,4), which causes a breach at every depth 190–198. The last pair tests, separately, whether the three late marks are all 4 and whether the last is 4. All 65,536 joint completions give these same three verdict bits. Thus a simultaneous perturbation of one packet does not invalidate the other packet's decision in this marked model.

For the lower bound freeze the ten nonessential toggles at their actual values. Any contiguous sum is then constant or equivalent, after subtracting a known constant, to one of 21 intervals on the six essential sites. A 64-state minimax search gives exact depth four. At a state S of possible inputs it returns zero for a constant report; otherwise it minimizes one plus the maximum of the depths of nonempty answer fibers for every informative question. This considers crossing intervals, not just queries internal to a packet. Consequently the two separate two-read certificates cannot share a read in this particular observer. The statement prices fixed finite panels, not a universal direct-sum law, a global cap guard, or Gilbreath's conjecture.

## Replay

```js

const S=191904001,T=191918001,p=[];
for(let x=S;x<=T;x+=2){let d=3;while(d*d<=x&&x%d)d+=2;if(d*d>x)p.push(x);}
const k=p.indexOf(191913031);if(p[k-1]!==191912783)throw Error('gap');
function row(lo,hi,dep){let A=p.slice(k+lo-dep,k+hi+1);for(let j=0;j<dep;j++)A=A.slice(1).map((x,i)=>Math.abs(x-A[i]));return A;}
function apex(A){while(A.length>1)A=A.slice(1).map((x,i)=>Math.abs(x-A[i]));return A[0];}


function checkAll() {
const lo=20,hi=120,A=row(lo,hi,172);
const J=[44,46,48,50,51,52,53,54,58,60,61,64,65,95,98,108]; 
for(let m=0;m<65536;m++){
 let B=A.slice();for(let x=0;x<16;x++)if(m>>x&1){const i=J[x]-lo;B[i]=4-B[i];}
 for(let d=172,L=B.length;d<=198;d++,L--){if(d===174||d===175){let actual=1;for(let i=70;i<L;i++)if(B[i]>4)actual=0;
 const expected=d===174?+((m>>13)===5):+(m>>15);if(actual!==expected)throw Error([m,d,actual,expected]);}
 if(d>=190){let actual=1;for(let i=0;i<L;i++)if(B[i]>4)actual=0; const expected=+((m&13)!==0); if(actual!==expected)throw Error([m,d,actual,expected]);}
 for(let i=0;i<L-1;i++)B[i]=Math.abs(B[i+1]-B[i]);
 }
}
return 65536;
}
function minimax() {
const lo=20,hi=120,A=row(lo,hi,172),J=[44,48,50,95,98,108],Tape=[];
for(let m=0;m<64;m++){
 let B=A.slice();J.forEach((j,i)=>{if(m>>i&1)B[j-lo]=4-B[j-lo];});
 const f=[];for(let d=172;d<=199;d++){if(d===174||d===175)f.push(+(Math.max(...B.slice(90-lo,121-lo-(d-172)))<=4));if(d===190||d===198)f.push(+(Math.max(...B)<=4));B=B.slice(1).map((v,i)=>Math.abs(v-B[i]));}
 Tape.push(f.join(''));
}
const all=(1n<<64n)-1n, colors=[...new Set(Tape)].map(t=>Tape.reduce((a,x,i)=>x===t?a|1n<<BigInt(i):a,0n));
const Q=[];for(let i=0;i<6;i++)for(let j=i;j<6;j++){
 const m=new Map();for(let z=0;z<64;z++){let v=0;for(let k=i;k<=j;k++)v+=((z>>k)&1)?4-A[J[k]-lo]:A[J[k]-lo];m.set(v,(m.get(v)||0n)|(1n<<BigInt(z)));}
 Q.push([J[i],J[j],[...m.values()]]);
}
const seen=new Map();function solve(s){if(colors.some(c=>(s&c)===s))return [0,null];if(seen.has(s))return seen.get(s);let best=[7,null];for(const [i,j,P] of Q){const b=P.map(p=>p&s).filter(Boolean);if(b.length<=1)continue;const d=1+Math.max(...b.map(x=>solve(x)[0]));if(d<best[0])best=[d,[i,j]];}seen.set(s,best);return best;}
return {T:Tape.map((x,i)=>[i,x]).filter(([i,x])=>i===Tape.indexOf(x)),bad:Tape.flatMap((s,i)=>{let want=(+(i>>3===5)).toString()+(+(i>>5===1)).toString()+(+(i%8!==0)).toString().repeat(2);return want===s?[]:[[i,s,want]];}),best:solve(all),seen:seen.size};
}
const count=checkAll(), r=minimax();
if(count!==65536||r.bad.length||r.best[0]!==4)throw Error([count,r]);
console.log({count,...r});
```
