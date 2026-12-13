# At raw gap cap ten, primes 11 and 13 force the second maximum drop

**Intake.** The [four-zero pulse and wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/112e648ff251edacb5aeaf3bdafa3aa157d16287/abstract-concepts/four-zero-grid-pythagorean-curvature-and-prime-wheel.md) rules out long height-two depth-zero pulses. The [mod-30 binary cutoff](https://github.com/eliottcassidy2000/math/commit/0e1f0539b07acc552c0b5707ba146a677ccb0ee5) covers raw gaps at most eight; [the mod-210 cap-ten survivor](https://github.com/eliottcassidy2000/math/commit/1df59d1ede85253720f5d3ebd3f20743ed3c4f0e) blocks a direct extension at modulus 210. The [Chase–Hunter–Tao inverse criterion](https://arxiv.org/html/2607.08712v1#S1.SS4) motivates looking at the next-height shallow strips rather than at every high value independently.

**Exact finite theorem.** Normalize by x=(gap/2)−1, so raw gaps 2,…,10 give x∈{0,…,4}. For units mod 210, a second-row strip valued in {0,2} has width at most **29**. For units mod 2310=210·11, a second-row strip valued in {0,3} has width at most **39**. On adjoining 13 (modulus 30030), the latter maximum falls to **33**. Consequently on actual consecutive primes above 11 whose starting gaps are at most ten, every apex at depth **41** or later is at most two; above 13 the bound improves to depth **35**. These depths are sharp for the stated wheel languages: a legal cone attains three at depths 40 and 34 respectively. Wheel sharpness is not asserted for actual consecutive primes.

**Proof.** The first drop from height four occurs within two cuts already mod three. An apex four at depth two requires all three entries to be 0 or 4 by maximum rigidity (express the apex as the difference of two values ≤4). The corresponding gaps 2 and 10 must alternate mod three on units. An alternating triple has equal first differences and second difference zero. Thus after two cuts height is at most three. More generally if a cone capped by H has apex H then induction forces every leaf to be 0 or H; one also needs the Lucas parity of its H-marks to be odd.

For fixed modulus M and target height H, use a state (r,a,b) recording the residue of the last position reached and the last two top-row letters. Appending c advances r by 2(c+1). Keep an edge precisely when the new residue is a unit and the emitted cell ||a−b|−|b−c|| is 0 or H. Because the state retains the actual integers, comparison signs are automatically shared by all prime clocks. Initial states are all legal first two-letter words, so paths of length L correspond exactly to width-L second-row strips. The stated transition graphs are acyclic, and the longest path lengths are 29,39,33; the replay checks all vertices and edges. A Boolean dynamic program accumulates parity only at Lucas submask addresses, verifying a height-three apex at the maximum strip width for both larger wheels. A full prime result would still need analogous control beyond cap ten, plus the positive-depth traps that a cap-two strip can support.

```js
function graph(M,C,h){
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
const Q=Array.from({length:M},(_,i)=>i).filter(r=>gcd(r,M)===1), I=new Map;
const E=[],rev=[],nodes=[];function get(r,a,b){const key=[r,a,b].join();if(!I.has(key)){I.set(key,nodes.length);nodes.push([r,a,b]);E.push([]);rev.push([]);}return I.get(key);}
for(let r of Q)for(let a=0;a<=C;a++)for(let b=0;b<=C;b++){const y=(r+2*(a+1))%M,z=(y+2*(b+1))%M;if(gcd(y,M)===1&&gcd(z,M)===1)get(z,a,b);}
for(const [i,[r,a,b]] of nodes.entries())for(let c=0;c<=C;c++){const z=(r+2*(c+1))%M,t=Math.abs(Math.abs(a-b)-Math.abs(b-c));if(gcd(z,M)===1 && (t===0||t===h)){let j=get(z,b,c);E[i].push([j,t,c]);rev[j].push(i);}}

return {nodes,E,inD:rev.map(x=>x.length)};
}
function check(M,h,want,best){
 const {nodes,E,inD}=graph(M,4,h),Q=[],dist=nodes.map(()=>0);
 for(let i=0;i<nodes.length;i++)if(!inD[i])Q.push(i);
 for(let i=0;i<Q.length;i++){const u=Q[i];for(const [v] of E[u]){
   dist[v]=Math.max(dist[v],dist[u]+1);if(!--inD[v])Q.push(v);
 }}
 if(Q.length!==nodes.length||Math.max(...dist)!==want)throw Error("DAG bound");
 if(best===null)return;
 let found=-1;
 for(let L=1;L<=want;L++){
   const t=L-1;let now=Uint8Array.from(nodes,()=>1);
   for(let j=0;j<L;j++){
     const next=new Uint8Array(nodes.length);
     for(let u=0;u<nodes.length;u++)if(now[u])for(const [v,x] of E[u]){
       let b=now[u];if(x&&((j&t)===j))b=((b&1)<<1)|((b&2)>>1);next[v]|=b;
     }
     now=next;
   }
   if(now.some(x=>x&2))found=t+2;
 }
 if(found!==best)throw Error("sharp Lucas apex");
}
check(210,2,29,null);
check(2310,3,39,40);
check(30030,3,33,34);

```
