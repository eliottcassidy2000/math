# Seven actual-prime panels: direct coarse certificate without the folded promises

The [three-seed result](./euclid-gilbreath-three-depth-ten-seeds-raw-bands-mod-three.md) replaced the exact seed-height reads in [Fermat's depth-ten argument](./fermat-gilbreath-prime-gate-parity-sets-and-three-named-reads.md), conditional on the cap and binary-even-lane promises. The same seven residual panels now have a direct certificate from raw bands and shared indexed residues alone. No folded-height promise is a premise; this is still a finite computation on seven interior panels, not the leading prime-2 wall.

For each raw half-gap, supply its parity and band {4k+1,4k+2,4k+3,4k+4}. Keep the residue mod 3 of the 76 distinct cone starts of the seven panels (each panel has 22 folded cells), plus seven additional residues at named indices. Their labels on the actual prime list are 8887, 1446689, 1446719, 1551731, 1551733, 1551853, 1551961. Only the index and residue are used by the verifier; the prime magnitudes in this list name the locations, not the values that candidate tapes must attain. The observations are selected from these actual panels. They can imply individual raw values, but no exact gap magnitude or endpoint span is **input**.

Starting in the recorded mod-3 state, choose either compatible half-gap and add twice its value modulo 3. Reject state 0 at every step; at a marked index also require the recorded nonzero residue. This overapproximates actual prime tapes. The final integer fold is computed for every survivor.

| Last-prime label | Raw gaps | Full compatible tapes | All have apex |
|---:|---:|---:|---:|
| 8933 | 32 | 2 | 0 |
| 8951 | 32 | 2 | 1 |
| 1446829 | 52 | 46 | 0 |
| 1446889 | 52 | 46 | 1 |
| 1446901 | 52 | 69 | 1 |
| 1552079 | 52 | 66 | 0 |
| 1552121 | 52 | 66 | 0 |

For a separate audit the same input also proves the original folded promises: on 76 distinct cones, imposing the smaller cap if a cell is used in an even lane, there are 1177 compatible single-cell tapes (counting separately per cone), at most 69 per cone; all satisfy the cap. This is not needed for the direct apex calculation. The seven extra marks are a feasible shared bank, not an optimality claim. A different feasible bank uses the prime wheel 3,5,7,11 with an initial residue mod 1155 and only three added mod-3 residues (8887, 1446703, 1551853); that uses more information per initial mark.

## Replay
The sieve prepares the observed inputs and labels their actual positions. Within find, the band/parity array, initial residue, and residue check indexed by position are the only data used to constrain completions. In particular a candidate change of prime magnitude is never rejected unless the residue check fails.

```js
const specs=[[10,8933],[10,8951],[30,1446829],[30,1446889],[30,1446901],[30,1552079],[30,1552121]];
const capped=[1446719,1551731,1551853,1551733,8887,1446689,1551961];
const N=1552121,com=new Uint8Array(N+1);
for(let i=2;i*i<=N;i++)if(!com[i])for(let j=i*i;j<=N;j+=i)com[j]=1;
const P=[];for(let i=3;i<=N;i+=2)if(!com[i])P.push(i);
const starts=new Set(specs.flatMap(([d,p])=>{
 const e=P.indexOf(p);return P.slice(e-d-22,e-d);
}));
const marks=new Set([...starts,...capped]);
const apex=w=>{let a=w.slice();for(let j=a.length-1;j>0;j--)for(let i=0;i<j;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];};
const find=(S,limit)=>{
 const bands=S.slice(1).map((p,i)=>{let x=(p-S[i])/2,b=1+4*Math.floor((x-1)/4);return b+(b%2!==x%2?1:0);});
 let n=0;const tape=[], hist={};
 function go(i,r){
  if(i===bands.length){let h=apex(tape);if(h>limit)throw Error("hot tape");hist[h]=(hist[h]||0)+1;n++;return;}
  for(let x of [bands[i],bands[i]+2]){let s=(r+2*x)%3;if(!s||marks.has(S[i+1])&&s!==S[i+1]%3)continue;tape[i]=x;go(i+1,s);}
 }
 go(0,S[0]%3);if(!n)throw Error("empty board");return [n,hist];
};
const cells=new Map();
for(const [d,p] of specs){
 const e=P.indexOf(p);
 for(let j=0;j<22;j++){let v=e-21+j,b=v-d-1,k=b+":"+v;cells.set(k,Math.min(cells.get(k)??3,j%2?3:1));}
 console.log(p,find(P.slice(e-d-22,e+1),1));
}
let count=0,max=0;
for(const [k,limit] of cells){let [b,v]=k.split(":").map(Number),n=find(P.slice(b,v+1),limit)[0];count+=n;max=Math.max(max,n);}
console.log(starts.size,cells.size,count,max);
```
