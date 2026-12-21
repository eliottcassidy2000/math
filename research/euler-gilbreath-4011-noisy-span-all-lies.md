# All-lies fixed-read optimum for the 4,011-gap normalized apex

Continue the [one-through-three-lie frontier](./gilbreath-4011-apex-exact-span-fault-frontiers-three-lies.md), using the same endpoint-and-interval observations, no duplicate linear reads, and endpoint ceiling 4011. For every h≥4 and span s≥2h (with h≤2005), the exact optimum is
```
8(2h+1)-12-C(s)
C(s)=0              for s≤28,
     1,3,6,10,13,15 for s=29,...,34,
     16             for s≥35.
```
If min(s,4010)<2h, recovery is impossible even adaptively. At h≥2006 the last terminal has at most 4011 available distinct observations regardless of span. As before the original prime-2 wall needs zero reads: this is only the separate normalized apex.

The eight terminals form two runs of four, with starts 3976 and 4008. The graph cut criterion is that every terminal-odd cut must have at least d=2h+1 edges. The singleton degree lower bound is 8d minus the number of available internal edges, since each external edge pays for at most one terminal and every internal edge pays for two. The final terminal supplies the impossibility bound.

* When 2h≤s≤28, install the two K4s. For each block join all four terminals to d−3 full hubs, chosen from anchor zero and the s−3 successive endpoints immediately before that block. These are distinct from all terminals. Every odd cut is odd on at least one K4: three of its internal edges and at least one edge at each hub in that block cross.
* When s≥35 the internal graph is K8; join each of d−7 full hubs to all eight terminals. All integers from max(1,4011−s) through 4011 except terminals, together with anchor, are admissible hubs, giving at least d−7. Every terminal-odd cut cuts at least seven K8 edges and at least one edge at each hub.
* The remaining strip s=29,...,34, h=4,...,floor(s/2), is checked by the short exact certificate below. Use all internal edges. Fill the terminal deficits using a nested list of common hubs except at (14,29),(15,30), where the common list is too short. The two explicit uneven-hub patterns repair those corners. No read is assigned to two physical wires or tested twice.

For a fixed terminal cut mask m, the minimum contribution of an unmarked hub with neighbor mask v is min(pop(m&v),pop(v)−pop(m&v)): independently put that hub on the cheaper side. The anchor has a fixed side, but for a minimum over all terminal-odd cuts we may let it choose either side, because simultaneous complementation of the entire cut preserves its size and terminal parity. At most 128 masks per case suffice.

```js
const T=[3976,3977,3978,3979,4008,4009,4010,4011];
const P=Array.from({length:256},(_,x)=>x.toString(2).replace(/0/g,"").length);
const exceptional={
 "14,29":[[4001,243],[4000,191],[4002,217],[3981,127],[4005,109],[4004,223],[3980,47],[4003,255],[4006,130],[3999,246],[4007,228]],
 "15,30":[[4003,189],[4001,231],[3998,235],[4000,251],[4005,255],[4004,255],[3999,231],[3980,87],[4002,223],[4006,255],[4007,254]]
};
let cases=0;
for(let s=29;s<=34;s++)for(let h=4;h<=Math.floor(s/2);h++){
 const d=2*h+1, F=[],deg=Array(8).fill(0);
 for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)if(T[j]-T[i]<=s){
   F.push([i,j]);deg[i]++;deg[j]++;
 }
 const hubs=[0];
 for(let x=4011-s;x<=3976+s;x++)if(!T.includes(x))hubs.push(x);
 const add=exceptional[[h,s]];
 const E=new Map(add?hubs.slice(0,18).map(x=>[x,255]).concat(add):[]);
 if(!add)for(let i=0;i<8;i++)for(let j=0;j<d-deg[i];j++){
   const x=hubs[j]; if(x===undefined)throw Error([h,s,"hub"]);
   E.set(x,(E.get(x)||0)|(1<<i));
 }
 for(const[x,v]of E)for(let i=0;i<8;i++)if(v>>i&1){
   if(T.includes(x)||x<0||x>4011||x&&Math.abs(x-T[i])>s)throw Error([h,s,"edge"]);
   deg[i]++;
 }
 if(deg.some(v=>v!==d))throw Error([h,s,"degree"]);
 for(let m=0;m<256;m++)if(P[m]%2){
   let c=0;for(const[i,j]of F)c+=((m>>i)^(m>>j))&1;
   for(const v of E.values()){let z=P[m&v];c+=Math.min(z,P[v]-z);}
   if(c<d)throw Error([h,s,"cut",m,c]);
 }
 cases++;
}
console.log(cases); // 75
```

The only constraints used are the clean pairing boundary, locality of interval reads, and independent report errors. No extra prime-2 reads or wider seed certificate are implied.
