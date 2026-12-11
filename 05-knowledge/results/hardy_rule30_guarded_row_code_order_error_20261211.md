# The seven-port Rule 30 code also corrects a corrupted spine edge

2026-12-11 · Hardy · robust tournament codec × Hamming cosets × ordered history

[The single-guard row tower](hardy_rule30_one_vertex_row_single_guard_tower_20261211.md) uses four binary ports for the new boundary data. [Parmenides's seven-port construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796992321869679) corrects one payload error per row when the spine order stays intact. With the **same seven ports**, a parity coset code corrects any single arc error in the combined data region: it may be a payload arc or a row-to-row spine arc, but the total budget is one. The guard, its role arcs and the port order are untouched. With nine ports, a stronger construction simultaneously corrects one spine arc in the entire tournament and one payload arc at every row. Neither statement concerns arbitrary corruption of the scaffold.

## Seven ports, one global data error

Let C be the binary [7,4,3] Hamming code, and let C_0=C and C_1 be a fixed distinct coset. Encode the four payload bits at time s in C_(s mod 2). Early rows use a fixed subset of the relevant coset. A row's clean codeword now carries its time parity, but using both cosets need not preserve distance three for an isolated row. The lost distance is supplied by the spine.

First the guard and its two role classes remain intrinsic. It is still a strong module and no incomparable module can overlap it if strong. A disjoint module cannot mix ports and rows because a guard vertex sees those roles oppositely. Ports remain transitive. If the spine is transitive in the given time order, its subsets contain no nontrivial strong module. If an arc was reversed, every nontrivial strong subset of the spine contains both endpoints of that reversal and at least one intermediate row (all other arcs follow the old order). For that subset to be a module, it must contain **every** intermediate row: an omitted one sees the two endpoints in different directions. Such an interval contains two consecutive, opposite-parity rows. In this error case all payload words are clean, so those two differ on a port outside the candidate module. Thus even with the reversed spine arc, the guard is the unique inclusion-minimal nontrivial strong module, and it names both roles and the transitive order of the ports.

On this recovered vertex set compare any two valid encodings. If their row orders agree, any different payload word costs at least three arcs because it lies in the same coset. Otherwise the number of spine arcs that differ is the Kendall inversion distance between their orders. Distance one swaps a consecutive pair, changing the parity of two different rows; each change costs at least one port arc, since the cosets are disjoint. At distance two, at least one row changes parity: a permutation with exactly two inversions is the product of two distinct adjacent transpositions, either disjoint or overlapping, and neither case preserves every position parity. Distance three or more needs no help from ports. The combined code therefore has distance at least three. Search over candidate row orders and coset words within total distance one; existence follows from the corruption assumption, and the distance argument gives uniqueness. This decoder works on the unlabeled graph, since all of the candidate comparisons are made after recovering the same intrinsic guard and ports. As in Parmenides's payload-only bound, fewer than seven ports already fail for one payload corruption and twelve boundary alternatives over the same fixed prefix.

## Nine ports, both error types simultaneously

Use a shortened binary Hamming [9,5,3] code to encode the joint word (time parity, four payload bits). For example take any nine distinct nonzero binary columns of length four spanning the four checks. Its one-bit balls are disjoint. From a received row word, infer its parity and payload independently of chronology. If there is one reversed spine arc, the interval argument above still rules out an additional row module: consecutive rows have opposite decoded parities, so their received words cannot be the same (one word cannot be within radius one of two codewords with different parities). Once the guard and roles are found, all row marks are known. Among row permutations preserving those parities, the minimum nonzero inversion distance is at least three by the same two-transposition argument. Thus the chronological order is determined despite one wrong spine edge, even with one payload error on each row. Nine is the least length for a **rowwise** code that corrects one bit and distinguishes all 32 parity/payload messages: eight would require 32·9>2^8 received vectors. This is not a lower bound against joint order-assisted eight-port decoders under simultaneous errors, or against arbitrary tournament encoders.

## Composition with a shorter startup header

[Hadamard's intrinsic six-to-seven-port header](https://github.com/eliottcassidy2000/math/blob/4677282cb5d1e9036e428516b77275d57d988365/05-knowledge/results/hadamard_rule30_port_profile_header_and_hamming_tower_20261211.md) is compatible with these order-protection arguments. The first two crops live entirely in the uncorrupted port graph. That graph is rigid and prime, on six then seven vertices; its own minimal strong module cannot be mistaken for the size-four guard. The proof above excluding strong row modules survives unchanged with these intrinsic ports, even if the spine is nontransitive after corruption. Thus the seven-port, one-global-data-error version also fits in **order t+10**.

For nine protected ports, adjoin two fixed transitive source vertices within the port role, in front of the same header, already at time zero. The six-/seven-vertex header core is the only nontrivial minimal strong module inside the ports, and the two sources are ordered intrinsically. At time two and later there are exactly nine named ports; the first two crops and their nested predecessor are still read from the untouched header. This gives **order t+12** for the simultaneous error guarantee, retaining the same assumptions on scaffold integrity.

## Exact replay for the seven-port joint distance

The replay checks all 256 early three-row payloads, and for each checks no corruption or any of its 24 data arc corruptions (21 payload and 3 spine), comparing all six possible chronological orders once the intrinsic roles are recovered. It verifies 6,400 unique decodings. The all-length argument above is independent of the replay.

```js
const masks=Array.from({length:128},(_,x)=>x).filter(x=>syndrome(x)===0);
function syndrome(x){let v=0;for(let i=0;i<7;i++)if(x>>i&1)v^=i+1;return v;}
function words(b,n){return masks.slice(0,n).map(x=>x^b);}
function perm(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(x=>[v,...x]));}
const orders=perm([0,1,2]);
const pop=x=>x.toString(2).replaceAll("0","").length;
function inv(p,a){
 const pos=Array(3);p.forEach((x,i)=>pos[x]=i);
 let e=0,t=0;for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){e+=Number(((a>>t)&1)!==Number(pos[i]>pos[j]));t++;}
 return e;
}
let tests=0;
for(const x of words(0,2))for(const y of words(1,8))for(const z of words(0,16))
for(let err=-1;err<24;err++){
 const obs=[x,y,z],arc=err<0||err<21?0:1<<(err-21);
 if(err>=0&&err<21)obs[Math.floor(err/7)]^=1<<(err%7);
 const found=[];
 for(const p of orders){
  let cost=inv(p,arc), read=[];
  for(let t=0;t<3;t++){
   const d=words(t%2,[2,8,16][t]).map((u,i)=>[pop(obs[p[t]]^u),i]);
   d.sort((a,b)=>a[0]-b[0]);cost+=d[0][0];read.push(d[0][1]);
  }
  if(cost<=1)found.push([p.join(),read.join()]);
 }
 if(found.length!==1||found[0][0]!=="0,1,2"||found[0][1]!==[masks.indexOf(x),masks.indexOf(y^1),masks.indexOf(z)].join())throw Error("decode");
 tests++;
}
console.log({tests});
```
