# A single hole forces the nearest mixed five-block fence up to 193

Take the [nearest wheel-admissible mixed five](https://github.com/eliottcassidy2000/math/blob/32969128af31ad22c731bd162a863ba77adeddc4/research/erdos-gilbreath-mixed-five-block-wheel-threshold.md): B,c,C,a,C with starts 0, 248064704256, 3912766840108, 4668144730746, 4960857143368. This follows the [shared 131-fence for the nearest mixed quadruple](https://github.com/eliottcassidy2000/abstract-structures/blob/114d6091bb3804622725b77390d62db60b9203b8/concepts/local-update-global-read/gilbreath-first-mixed-quad-shared-fence-131.md). A cap B requires a shared phase for each prime at most B, never dividing a mark, and gives every unmarked internal site of each tested block a divisor at most B. Gaps *between* blocks are not tested.

**Finite exact.** The first shared cap is **193**. There are **493,146,823,260** valid start phases modulo 193#. All of them fix start ≡ **131 mod 193**. Requiring only four blocks' holes (but keeping all five sets of marks), deleting block 4 drops the cap to 157; deleting any other block leaves it at 193. Reflection preserves the cap and number of phases.

The sharp obstruction is the hole at offset 130 within block 4, or offset 4,668,144,730,876 from the first start. For each prime through 191 some mark has the same residue as this hole. Thus it cannot be guarded without also losing a marked site, as long as the first start is above 193. No mark has this residue modulo 193. Before 193, this is the only hole that *individually* lacks a guard; the full guardability test still needs all phases to agree. At cap 193, choosing the hole as a guard forces the congruence 131 and exact joint feasibility follows by the partition-sum replay.

This gives a prime-adjacency restriction without a fence assumption: **if this exact five-block configuration occurs on consecutive primes above 193, the named hole has no prime factor below 193.** To occur with a 193-fence requires one of the claimed phases, but a phase is not a prime certificate and an actual occurrence with larger hole factors need not have this phase.

At cap 191 the single hole above is the entire obstruction: omit just that hole and all other holes already admit a joint fence at **173**, and not before. Lower the remaining cap further and there is a separate incompatibility. Omitting the forced hole, at cap 157 the unique smallest conflicting set has four holes (offsets 248064704322, 248064704538, 4668144730750, 4668144730888); at both 163 and 167 the unique smallest conflicting set has seven holes. The replay tests all subsets of the residual holes by the downward closure of the reachable masks. The four-block example’s ten-hole obstruction and the five-block example’s one-hole obstruction are therefore structurally different, not just different cutoff numbers.

## Replay

Twenty primes have only one allowed residue; they discharge all but 19 holes. The DP counts by exact union of those remaining guarded holes, multiplying by the number of residues giving each local mask. CRT makes multiplication and subsequent sums exact. The cutoffs reported are above 79, so every forced early guard used in that compression is available when a claimed solution first appears. The same computation scans the earlier prefixes as a relaxation, which is enough for exclusions there.

```js
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
const h=[0,248064704256,3912766840108,4668144730746,4960857143368];
const Z=[1,5,2,3,2].map(i=>X[i]), A=Z.flatMap((b,i)=>b.map(x=>x+h[i]));
const H=Z.flatMap((b,i)=>Array.from({length:b.at(-1)-1},(_,k)=>k+1)
   .filter(x=>!b.includes(x)).map(x=>[i,h[i]+x]));
const P=Array.from({length:192},(_,i)=>i+2)
  .filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});
const R=P.map(p=>{const bad=new Set(A.map(x=>(p-x%p)%p));return Array.from({length:p},(_,i)=>i).filter(r=>!bad.has(r));});
const U=H.filter(([,x])=>P.every((p,i)=>R[i].length!==1||(x+R[i][0])%p));
if(U.length!==19||P.filter((p,i)=>R[i].length===1).length!==20)throw Error("forced");
const F=(1<<U.length)-1, G=[31,30,29,27,23,15].map(w=>U.reduce((a,[i],k)=>a|((w>>i&1)<<k),0)), C=G.map(()=>0);
let S=new Map([[0,1n]]);
for(let i=0;i<P.length;i++){
 const A=new Map, T=new Map;
 for(const r of R[i]){const m=U.reduce((z,[,x],k)=>z|((+(0===(x+r)%P[i]))<<k),0);A.set(m,(A.get(m)??0n)+1n);}
 for(const [m,w] of A)for(const [l,n] of S)T.set(m|l,(T.get(m|l)??0n)+w*n);
 S=T;for(let k=0;k<G.length;k++)if(!C[k]&&[...S.keys()].some(m=>(m&G[k])===G[k]))C[k]=P[i];
}
const x=h[3]+130;
if(x!==4668144730876||A.includes(x)||
 P.slice(0,-1).some(p=>!A.some(a=>(a-x)%p===0))||A.some(a=>(a-x)%193===0)||
 (193-x%193)%193!==131||C.join()!=="193,193,193,193,157,193"||S.get(F)!==493146823260n)
 throw Error("fence");

// Smaller cores after omitting the one individually unguardable hole.
const crit=1<<U.findIndex(([,y])=>y===x), other=F^crit;
const core4=[248064704322,248064704538,4668144730750,4668144730888];
const core7=[248064704322,248064704350,248064704538,3912766840336,4668144730750,4668144730888,4960857143568];
let V=[0], first=0;
for(let i=0;P[i]<=173;i++){
 const D=new Set(R[i].map(r=>U.reduce((m,[,y],k)=>m|((+(0===(y+r)%P[i]))<<k),0)));
 const b=new Uint8Array(F+1), T=[];
 for(const d of D)for(const m of V){const u=d|m;if(!b[u]){b[u]=1;T.push(u);}}
 V=T;
 if(!first&&b[other])first=P[i];
 if([157,163,167].includes(P[i])){
  for(let k=1;k<=F;k<<=1)for(let m=0;m<=F;m++)if(!(m&k))b[m]|=b[m|k];
  let k=20,W=[];
  for(let m=1;m<=F;m++)if(!(m&crit)&&!b[m]){
   const z=m.toString(2).replace(/0/g,"").length;
   if(z<k){k=z;W=[];}if(z===k)W.push(m);
  }
  const expected=P[i]===157?core4:core7;
  if(k!==expected.length||W.length!==1||
     U.filter((_,j)=>W[0]>>j&1).map(([,y])=>y).join()!==expected.join())throw Error("minimum core");
 }
}
if(first!==173)throw Error("singleton omission");

```
