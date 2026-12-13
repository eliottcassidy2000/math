# Sharp sparse slope and exact equality for the A203069 obstruction clock

For S={0,1,3,6,7,10,12,13,15,18,21}, every cyclic clock of length N has translational cover size at least **ceil(N/8)**. This proves **alpha=1/8** in the [eventual-periodicity theorem](https://github.com/eliottcassidy2000/math/commit/12a04508da15c1edd98f0dc99e522faf81b8eb4c) for deletion-minimal covers. It does not determine the maximum-size slope. For multiples of eight one start per eight sites covers because S maps onto all eight classes mod 8; it is minimal because a cover after any deletion would violate the lower bound.

## Reduce the state space from ternary to binary

The minimum of all covers is automatically deletion-minimal. For a lower bound we can therefore discard the private-residue flag and keep just the previous 21 start bits. Every bit 1 covers its current site, so the only forbidden edge is appending 0 when none of the earlier S-offset bits hits the site. Assign cost 8x−1 to the edge appending x. Every cyclic cover is a closed walk, even for periods ≤21: read the same infinite periodic word and count each actual offset. It is enough to exhibit an integer potential d satisfying d(next)≤d(cur)+8x−1 on every allowed edge. Summing telescopes.

The replay starts with all distances zero and relaxes allowed edges to construct the potential. It checks the inequality independently on every edge of all 2^21 states before making deductions. Updates: 1,059,732; minimum d: −21. No numerical cycle-mean approximation enters.

## Every exact density-1/8 word, up to rotation

An equality word uses only tight edges of the exhibited potential. Delete vertices with no tight incoming or outgoing edge, then retain only strongly connected components that contain cycles. The replay gives components of size **8, 24, 48**, with the following word description (each named bit marks a start).
- The 8 component repeats `00100000`.
- The 24 component repeats `001000000000000000100010`.
- The 48 component, after suppressing nonbranching vertices, allows an arbitrary cyclic concatenation of `010100000000000000000001` and `110000000000000000000001`. The two branch vertices have the same two outgoing word choices; the chosen word determines the next branch vertex.

These are all equality cases. Every classified tight circuit is a cover and minimal at its length. In particular, an equality pattern need not come from one fixed short-period template. This concerns finite modular obstruction patterns, not occurrence of prime clusters.

The classification also counts rooted equality words exactly. There are none if 8 does not divide N, and exactly 8 if 8 divides N but 24 does not. For N=24m there are **32+24·2^m**. The two simple cycles give 8+24 words. In the branching component, count pairs of a rooted word and a distinguished branch position. At each of the N clock positions there are 2^m ways to choose the m blocks beginning at a branch there; each word appears m times. Thus this component gives 24·2^m. Up to rotation the branching words are exactly binary necklaces of length m: the branch positions are intrinsic to the 21-bit state word, so rotations taking one branch start to another shift by whole blocks. No extra symbol-swapping quotient is taken.

## Archive ledger

- [September Collatz mean-payoff game](https://github.com/eliottcassidy2000/math/blob/0e0301490cc82d95c67978cd2e35158ef4a90f84/01-canon/theorems/THM-4486-min-max-cycle-density-game.md): use a potential to certify every cycle, rather than search several periods. The strategic adversary in that game has no analogue in this one-player cover.
- [October negative-cycle shadow](https://github.com/eliottcassidy2000/math/blob/70be6f6822a5ac4873105e3c627a91914081be5b/05-knowledge/results/collatz_negative_cycle_shadow_20261004.md): distinguish a repeatable clock word from an integral realization. Here periodic Boolean trajectories really do define exact modular covers; no integer Collatz or prime occurrence follows.
- [March self-converse tournament backbone](https://github.com/eliottcassidy2000/math/blob/76613231b66a6c262d7e6687ee683c6ac67b3c4d/05-knowledge/results/sc_backbone_s197.out): inspect connected components of the constrained graph, not only the size of the full graph. Tight-edge pruning here is justified by telescoping, not by a self-converse quotient.

## Replay (JavaScript / Node)

```js
const S=[0,1,3,6,7,10,12,13,15,18,21], W=21,N=2**W,full=N-1;
const mask=S.slice(1).reduce((x,s)=>x|1<<(s-1),0);
const d=new Int32Array(N),inQ=new Uint8Array(N).fill(1),Q=new Int32Array(N+1);
for(let m=0;m<N;m++)Q[m]=m;let i=0,j=N,steps=0,updates=0,min=0;
while(i!==j){
 const m=Q[i];if(++i===Q.length)i=0;inQ[m]=0;
 for(let x=(m&mask)?0:1;x<=1;x++){
   const v=((m<<1)&full)|x,z=d[m]+8*x-1;
   if(z<d[v]){
     updates++;d[v]=z;min=Math.min(min,z);
     if(min<-20000||updates>150000000)throw Error("potential sanity cap");
     if(!inQ[v]){inQ[v]=1;Q[j]=v;if(++j===Q.length)j=0;}
   }
 }
 steps++;
}
for(let m=0;m<N;m++)for(let x=(m&mask)?0:1;x<=1;x++)if(d[((m<<1)&full)|x]>d[m]+8*x-1)throw Error("not feasible");

const idg=new Uint8Array(N),odg=new Uint8Array(N),queue=new Int32Array(N), removed=new Uint8Array(N);
const out=(m,x)=>((m<<1)&full)|x;
const good=(m,x)=>((m&mask)||x)&&d[out(m,x)]===d[m]+8*x-1;
for(let m=0;m<N;m++)for(let x=0;x<=1;x++)if(good(m,x)){odg[m]++;idg[out(m,x)]++}
let tail=0;
const de=(m)=>{if(!removed[m]&&(!idg[m]||!odg[m])){removed[m]=1;queue[tail++]=m;}};
for(let m=0;m<N;m++)de(m);
for(let head=0;head<tail;head++){
 const m=queue[head], x=m&1; 
 for(let u of [m>>>1,(m>>>1)|(N>>>1)])if(!removed[u]&&good(u,x)){odg[u]--;de(u);}
 for(let x=0;x<2;x++){const u=out(m,x);if(!removed[u]&&good(m,x)){idg[u]--;de(u);}}
}
const core=[];for(let m=0;m<N;m++)if(!removed[m])core.push(m);

const ed=m=>[0,1].filter(x=>good(m,x)&&!removed[out(m,x)]).map(x=>out(m,x));
const reaches=m=>{const a=[m],s=new Set(a);for(const u of a)for(const v of ed(u))if(!s.has(v)){s.add(v);a.push(v)}return s};
const seen=new Set(), scc=[];
for(const m of core)if(!seen.has(m)){const a=[...reaches(m)].filter(u=>reaches(u).has(m));a.forEach(u=>seen.add(u)); scc.push(a);}
const cyc=scc.filter(a=>a.length>1||ed(a[0]).includes(a[0]));
const skeleton=cyc.map(a=>{const split=a.filter(m=>ed(m).filter(u=>a.includes(u)).length>1);
 const v=split.length?split:[a[0]];
 return {n:a.length,segments:v.map(m=>[m,ed(m).filter(u=>a.includes(u)).map(u=>{let z=[u];while(!v.includes(u)){u=ed(u).find(x=>a.includes(x));z.push(u)}return [u,z.length,z.map(x=>x&1).join("")]})])};});
if(steps!==2106498||updates!==1059732||min!==-21||core.length!==123||
 JSON.stringify(skeleton)!==JSON.stringify([
 {n:48,segments:[[1,[[1048577,24,"010100000000000000000001"],[1,24,"110000000000000000000001"]]],[1048577,[[1048577,24,"010100000000000000000001"],[1,24,"110000000000000000000001"]]]]},
 {n:24,segments:[[34,[[34,24,"001000000000000000100010"]]]]},
 {n:8,segments:[[8224,[[8224,8,"00100000"]]]]}]))throw Error("unexpected tight graph");
console.log({steps,updates,min,core:core.length,skeleton});
```
