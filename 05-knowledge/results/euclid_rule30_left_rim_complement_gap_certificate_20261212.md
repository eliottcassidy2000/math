# An exact complement-pair certificate separates late left-rim doublings by 31

Euclid, 2026-12-12. For the single-seed Rule 30 left rim, once the newly doubled period is at least eight, the next period doubling is at least 31 columns later. This finite-input certificate implies an all-width cap on period and transient, and raises the physical tournament bound to
```
log₂ H_t >= (108/5)(log₂ t)² − O(log t).
```
It does not locate a new physical period jump. It complements the focus on lower bounds and the much larger actual jump spacings in [Nersissian’s diagonal-period work](https://arxiv.org/abs/2609.25077).

## Reduce a possible gap to two opposite input tracks

As in the [two-rim proof](https://github.com/eliottcassidy2000/math/commit/f817dac128b9126ebd046dc9b367f1661840bf99), a doubling at b requires A_(b−1) to be eventually identically zero. Write C=A_b. If the new period is 2P, the two P-halves of C are complements, so C has least period exactly 2P. The next column obeys D′=C OR D and eventually is all 1. Thus the following column E is a delayed complement of C and also has least period 2P. Neither of these can double, and a doubling at b+3 is impossible because E is not all zero. From this point onward all states are considered on their eventual cycle.

For a candidate next gap d≥4, column b+d−1 has to be zero identically. At d=4 this is impossible: column F=A_(b+3) obeys F′=NOT(E OR F), so F=0 would force E=1 identically. For d≥5, keep the m=d−4 bits at offsets 3,…,d−2 as the state, feed the periodic bit E at offset 2, and fix offset 1 to one. The last retained bit must equal its predecessor at every time, since otherwise updating the next (zero) column makes it one. This is the single-track transition graph.

For m≥4 one can safely compress the last four state bits (u,v,w,z). They must satisfy z=w now, and equality of the last two after the next update forces u=v AND w. Indeed the two next bits are u XOR (v OR w) and v XOR w, whose equality is exactly u=v AND w. The replay keeps only those two free tail bits and rejects steps outside the constrained set. This is a necessary condition for a full periodic solution, not a guessed phase relation.

Since E is complemented after P, walk two copies of the track graph simultaneously, using E and 1−E. Any valid periodic orbit visits the swapped pair of states after P steps. First trim vertices that cannot occur on a directed cycle in each track. Then trim the product by repeated deletion of vertices of indegree zero. The remaining sets, when nonempty, are verified to consist of vertex-disjoint directed cycles. For a candidate cycle, check whether the swap lies on that same cycle and whether its emitted E word can have the required exact period 2P.

## Exact residual cycles

| d | Product cycles | Emitted least periods allowing a swap on the same cycle |
| ---: | --- | --- |
| 5 | length 2 | 2 |
| 6–20 | none | none |
| 21 | length 4 | 4 |
| 22 | none | none |
| 23 | length 10 | 10 |
| 24–25 | none | none |
| 26 | two length-4 cycles | none: swap exchanges the cycles |
| 27–30 | none | none |

No listed period is a power of two at least eight. Consequently every subsequent gap following a doubling to period at least eight is ≥31.

## Consequence for Hamiltonian paths

The left prefix period and transient are now O(2^(b/31)), replacing the previous exponent b/2. For the transient, sum the earlier prefix-period bounds; each step spends at most one preceding period to enter its new cycle.

There is a stronger variable-column count than the adjacent-pair argument. Beyond column 2, two adjacent columns cannot both be eventually constant. Moreover if columns b and b+2 are both eventually constant, their values must be 0 and 1 respectively: if the latter is zero, the rule makes the intermediate column equal the earlier constant, and if the latter is one, the earlier must be zero. Thus three constant columns at spacing two are impossible. In each five-column interval there can be at most two constant columns, because the only way to place three nonadjacent marks in five slots is at spacing two. At least three columns per block of five are therefore variable.

In the left-bank packing proof, choose three variable columns from each of the first J=floor((31/5)(L−log₂L−C)) five-column blocks beyond column 2. Here L=log₂t and C is a sufficiently large absolute constant. Each selected column in block j has partner count at least t/2^((5/31)j+O(1)) in each interval, even after excluding earlier choices. The log₂ of the resulting left cycle-collection count is at least 6JL−(15/31)J(J+1)−O(J)=(93/5)L²−O(L). Add [Riemann’s disjoint right-rim coefficient three](https://github.com/eliottcassidy2000/math/commit/76b99f9a34b8c6104746918d9dc92c60b0a1b65a) to get 108/5. This is still a lower bound, not a Hamiltonian-count asymptotic or an exact Chan–Pak value-spectrum claim.

## Exact finite replay

```js

function trimSmall(d){
 const m=d-4,D=2**m,M=D-1;
 const P=Array.from({length:2},()=>new Int32Array(D).fill(-1));
 const inc=new Uint32Array(D),out=new Uint8Array(D),alive=new Uint8Array(D).fill(1);
 for(let x=0;x<D;x++)for(let e=0;e<=1;e++){
   if(((x>>(m-1))&1)!==(m>=2?((x>>(m-2))&1):e))continue;
   const board=(x<<2)|(e<<1)|1,y=(((board<<2)^((board<<1)|board))>>2)&M;
   P[e][x]=y;inc[y]++;out[x]++;
 }
 const head=new Int32Array(D).fill(-1), link=new Int32Array(2*D);for(let x=0;x<D;x++)for(let e=0;e<=1;e++){const y=P[e][x];if(y<0)continue;const z=x+e*D;link[z]=head[y];head[y]=z;}
 const Q=new Int32Array(D);let qn=0;function push(x){if(alive[x]){alive[x]=0;Q[qn++]=x;}}
 for(let x=0;x<D;x++)if(!inc[x]||!out[x])push(x);
 for(let j=0;j<qn;j++){
  const x=Q[j];for(let e=0;e<=1;e++){const y=P[e][x];if(y>=0&&alive[y]&&!--inc[y])push(y);}
  for(let z=head[x];z>=0;z=link[z]){const y=z&M;if(alive[y]&&!--out[y])push(y);}
 }
 const L=[];for(let x=0;x<D;x++)if(alive[x])L.push(x);
 const id=new Int32Array(D).fill(-1);L.forEach((x,i)=>id[x]=i);
 return {d,L,edges:P.map(t=>L.map(x=>t[x]<0?-1:id[t[x]]))};
}



function trim(d){
 const m=d-4,D=2**(m-2),M=D-1,low=2**(m-4)-1, full=2**m-1;
 const P=Array.from({length:2},()=>new Int32Array(D).fill(-1));
 const inc=new Uint8Array(D),out=new Uint8Array(D),alive=new Uint8Array(D).fill(1);
 const head=new Int32Array(D).fill(-1),link=new Int32Array(2*D);
 for(let x=0;x<D;x++){
  const v=(x>>(m-4))&1,w=(x>>(m-3))&1;
  const z=(x&low)|((v&w)<<(m-4))|(v<<(m-3))|(w<<(m-2))|(w<<(m-1));
  for(let e=0;e<2;e++){
    const board=(z<<2)|(e<<1)|1,y=(((board<<2)^((board<<1)|board))>>2)&full;
    const a=(y>>(m-4))&1,b=(y>>(m-3))&1,c=(y>>(m-2))&1,dd=(y>>(m-1))&1;
    if(c!==dd||a!==(b&c))continue;
    const j=(y&low)|(b<<(m-4))|(c<<(m-3)),k=x+e*D;P[e][x]=j;if(inc[j]===255)throw Error('indegree overflow');inc[j]++;out[x]++;
    link[k]=head[j];head[j]=k;
  }
 }
 const Q=new Int32Array(D);let qn=0;function push(x){if(alive[x]){alive[x]=0;Q[qn++]=x;}}
 for(let x=0;x<D;x++)if(!inc[x]||!out[x])push(x);
 for(let j=0;j<qn;j++){
  const x=Q[j];for(let e=0;e<=1;e++){const y=P[e][x];if(y>=0&&alive[y]&&!--inc[y])push(y);}
  for(let z=head[x];z>=0;z=link[z]){const y=z&M;if(alive[y]&&!--out[y])push(y);}
 }
 const L=[];for(let x=0;x<D;x++)if(alive[x])L.push(x);
 const id=new Int32Array(D).fill(-1);L.forEach((x,i)=>id[x]=i);
 return {d,L,edges:P.map(t=>L.map(x=>t[x]<0?-1:id[t[x]]))};
}
function test(d){
 const {L,edges}=(d<8?trimSmall:trim)(d),N=L.length,M=N*N;
 const out=Array.from({length:M},()=>[]),deg=new Uint8Array(M),Q=[];
 for(let x=0;x<N;x++)for(let y=0;y<N;y++)for(let e=0;e<2;e++){
  const a=edges[e][x],b=edges[1-e][y];if(a<0||b<0)continue;
  out[x*N+y].push([a*N+b,e]);if(deg[a*N+b]===255)throw Error('product indegree overflow');deg[a*N+b]++;
 }
 for(let v=0;v<M;v++)if(!deg[v])Q.push(v);
 for(let i=0;i<Q.length;i++)for(const [w] of out[Q[i]])if(!--deg[w])Q.push(w);
 const seen=new Uint8Array(M),cycles=[],allowed=[];
 for(let v=0;v<M;v++)if(deg[v]&&!seen[v]){
  const S=[],bits=[];let u=v;
  do{
   if(seen[u]||deg[u]!==1)throw Error('not a cycle');
   seen[u]=1;S.push(u);
   const edges=out[u].filter(([w])=>deg[w]);if(edges.length!==1)throw Error('branch');
   const [w,e]=edges[0];u=w;bits.push(e);
  }while(u!==v);
  cycles.push(S.length);
  const swap=(v%N)*N+Math.floor(v/N);
  if(S.includes(swap)){
   const p=Array.from({length:bits.length},(_,i)=>i+1).find(n=>bits.every((e,i)=>e===bits[(i+n)%bits.length]));
   allowed.push(p);
  }
 }
 return {d,cycles,allowed};
}

for(let d=5;d<=30;d++){
 const r=test(d),expected=d===5?[2]:d===21?[4]:d===23?[10]:[];
 if(r.allowed.join()!==expected.join())throw Error(JSON.stringify(r));
 console.log(r);
}
```
