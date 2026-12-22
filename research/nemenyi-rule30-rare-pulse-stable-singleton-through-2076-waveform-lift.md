# Rule 30 rare-pulse stable singleton frontier through depth 2076

2026-12-22. Euclid's [all-depth unique sink SCC theorem](https://github.com/eliottcassidy2000/math/blob/697effce61929b040e3df5ca35691111254b4dd4/research/euclid-rule30-all-depth-rare-pulse-sink-and-28-permutive-rule-classification.md) leaves open whether the one sink contains multiple cycles. We extend the exact singleton frontier with an algorithm using only the stable lifts and finite-transient/periodic signals rather than the exponentially large physical-state graph.

**Result.** At every depth 1..2076 the sink contains exactly one zero-drive cycle. Stable period changes at depths 1,2,4,10,18,66 to 1,3,6,12,24,48, respectively. Over its unique stable parent the four-state return map offers two cycles only at 8,651,1953; their exact single-pulse destination counts are:
- k=8: from candidate0, all six phases return to0. From candidate1, five return to0 and one to1. Only0 is a sink.
- k=651: both candidates have 48 phases, all return to1.
- k=1953: both candidates have 48 phases, all return to0.
At depth2077 there are again two period48 candidates; this is the next possible multicycle sink, unresolved here. The waveform prefix lengths after a single pulse reach 17,3671,10645 at the three resolved splits respectively; these count the transient part of the actual top output, not full-stack return time.

## Exact reduction
Gate maps are G0=(0,2,3,3), G1=(2,0,1,1); next output is G_b(s)>>1. For a periodic lower cycle of period P, form the return map on just four possible upper gate states, by feeding the parent output at each of its P next phases. Every periodic lift is a cycle of this map, and has period P times its return-cycle length. By Euclid's sink projection theorem, if the lower stable component has one cycle and this return map has one periodic cycle, the unique lift must be the upstairs stable cycle. Only when it splits must we test the rare pulses.

For a pulse, represent every input stream as finite prefix plus periodic tail. Apply the gate to the prefix once. Then iterate the four-state return map of the tail until a state repeats, making the output exactly periodic. Trim any prefix suffix already matching the periodic tail backward, adjusting the tail rotation. Pass this exact signal to the next gate. At most four complete tail periods are required per layer, so if stable periods stay <=P, the work per pulse is O(k^2 P) and memory O(kP). Two aligned lifts share their entire lower stack, allowing the common first k-1 layers to be processed once per phase. The destination is identified by its **top periodic necklace**: the entire lower stack is uniquely recovered by iterating the direct identity b_t=z_t XOR (z_(t-1) OR z_(t-2)); cyclic rotation corresponds to rotation of the full cycle. No phase-dependent information is lost in this destination read.

## Executable replay
The following exact algorithm was run through2077. The three split tables are computed without generating any transient state graph. It verifies that the top necklaces distinguish the candidates; target reads are checked against them on every pulse.
```js
const G=[[0,2,3,3],[2,0,1,1]];
function lifts(C,k){
 let P=C.length,shift=2n*BigInt(k-1),lowshift=shift-1n;
 let b=C.map((_,i)=>Number((C[(i+1)%P]>>lowshift)&1n));
 let seen=new Set,res=[],ret=[];
 for(let s0=0;s0<4;s0++){
  let next=s0;for(let v of b)next=G[v][next];ret.push(next)
 }
 for(let s0=0;s0<4;s0++){
  let next=s0,p=[],m=new Map;
  while(!seen.has(next)&&!m.has(next)){m.set(next,p.length);p.push(next);next=ret[next]}
  if(m.has(next)){
   let cyc=p.slice(m.get(next)),U=[],s=cyc[0];
   for(let i=0;i<P*cyc.length;i++){
    U.push(C[i%P]|(BigInt(s)<<shift));s=G[b[i%P]][s]
   }res.push(U)
  }p.forEach(s=>seen.add(s))
 }return{res,ret}
}
function layer(pre,tail,st){
 let out=new Array(pre.length),T=tail.length;
 for(let i=0;i<pre.length;i++){st=G[pre[i]][st];out[i]=st>>1}
 let seen=new Int32Array(4).fill(-1),n=0;
 while(seen[st]<0){
  seen[st]=n;for(let i=0;i<T;i++){st=G[tail[i]][st];out.push(st>>1)}n++
 }
 let cut=pre.length+seen[st]*T;tail=out.slice(cut);let off=0;
 while(cut>0&&out[cut-1]===tail[(off+tail.length-1)%tail.length]){
  cut--;off=(off+tail.length-1)%tail.length
 }
 pre=out.slice(0,cut);if(off)tail=tail.slice(off).concat(tail.slice(0,off));
 return[pre,tail]
}
function canon(w){let s=w.join(""),d=s+s,b=s;for(let i=1;i<s.length;i++){let q=d.slice(i,i+s.length);if(q<b)b=q}return b}
function edges(cand,k){
 const targets=cand.map(a=>canon(a.map(s=>Number((s>>BigInt(2*k-1))&1n))));
 if(new Set(targets).size!==cand.length)throw Error("alias");
 let E=cand.map(()=>new Map),max=0;
 for(let i=0;i<cand[0].length;i++){
  let s=cand[0][i],pre=[1],tail=[0];
  for(let j=0;j<k-1;j++){[pre,tail]=layer(pre,tail,Number(s&3n));s>>=2n}
  for(let j=0;j<cand.length;j++){
   let [p,w]=layer(pre,tail,Number((cand[j][i]>>BigInt(2*k-2))&3n));
   max=Math.max(max,p.length);
   let t=targets.indexOf(canon(w));if(t<0)throw Error('target');
   E[j].set(t,(E[j].get(t)||0)+1)
  }
 }return {E:E.map(e=>[...e]),max}
}
let C=[3n],amb=[],changes=[[1,1]];
for(let k=2;k<=2077;k++){
 let {res,ret}=lifts(C,k),old=C.length;
 if(res.length>1){
  if(k===2077){console.log({k,ret,amb,changes});break}
  let r=edges(res,k);console.log({k,...r});amb.push({k,...r});
  let i=r.E.findIndex((x,i)=>x.length===1&&x[0][0]===i);
  if(i<0)throw Error("no singleton sink");C=res[i]
 }else C=res[0];
 if(C.length!==old)changes.push([k,C.length])
}
```
At depth1953 the two candidate words are respectively
101110001000100000000001000101000010110000000100
000001010011001111111110011000101100001011111001
in the shared lower alignment; all96 pulses enter the first. The k651 return map [0,0,3,3] selects its second candidate at every phase. At2077 the return map is [0,1,0,0] in the replay alignment.

## Historical connections
- [Marked prefix-xor repair compiler for Rule30](https://github.com/eliottcassidy2000/math/commit/69fea24d089a9d3b0325c906155cd4c9ab76c877) motivates direct cyclic comparison rather than enumerating unrelated necklaces.
- [June tournament H unlock table](https://github.com/eliottcassidy2000/math/commit/90689b95616e8f7634502cf75b6c77412c93330d) keeps exact unlock depths rather than extrapolating from gaps; here the split depths differ sharply from the period-growth depths.
- [July tower closure via ternary necklace functional equation](https://github.com/eliottcassidy2000/math/commit/6607565a65fd8398bfc36ab77631cf3b8ab90176) suggests canonical recursive factorization: here the four-state return map completes each layer, and the stable projection selects the relevant components.

This is rare-noise stability of the inverse stack, not an impulse-center prize result or proof of Gilbreath.


## Extension: resolved 2077, next split 3125

The exact same waveform replay at k=2077 returns E=[[1,48],[1,48]] when recorded as the two per-source destination lists: all96 phases choose candidate1. Maximum top transient 11238. Choose this lift, then every return map has exactly one cycle through depth3124, with period48 unchanged. The first next split is at depth3125, whose common-aligned return map is [0,1,1,1]. Thus the verified singleton frontier is now **3124**, and the next unresolved split is 3125. To replay this extension change the top loop bound from2077 to3125 and change its break condition likewise; the full 2077 waveform test is executed with the original algorithm, no additional assumption. The resulting split depth list is 8,651,1953,2077,3125.

Three striking numerical echoes from unrelated archives, not causal mathematical identifications:
- [The 651-edge Erdős600 degree-profile frontier](https://github.com/eliottcassidy2000/math/commit/8f03be27050c40855ecb38be5d3d755cdf995c03) used D=31 and T=217; the first long split depth651=3*217 and the next1953=9*217. Retaining the charge profile, rather than just the edge total, is a parallel to retaining phase words rather than periods.
- [November two-cycle tournament count frontier](https://github.com/eliottcassidy2000/math/commit/e8f338db6e327bd21ad25d05906beaea9394300c) has the exceptional count 67, and a uniquely Hamiltonian lower frontier 3125. Here 2077=31*67 and the next return-map split is3125; these are numerical echoes only.
- [Anchor distance3125 exact fixed-reserve medians](https://github.com/eliottcassidy2000/math/commit/a837966cecee84ab4e62b6539c0ba962dfc8a2d0) retained 3125 marked principal classes and 2883/228/14 Pareto multiplicities rather than only one cost. The Rule30 split at the same number concerns a distinct two-sheet choice, not an identification of those carriers.
