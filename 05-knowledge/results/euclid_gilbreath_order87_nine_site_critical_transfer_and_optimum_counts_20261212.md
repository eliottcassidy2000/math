# Critical transfer and optimum counts for the unrestricted nine-site bank

Independently of [Kaczynski's pair-obstruction proof](https://github.com/eliottcassidy2000/math/commit/ae78f48a6c40f95ca1cecb02112cd7eac0317997), the original [nine-window transfer](https://github.com/eliottcassidy2000/math/commit/2ac0c7c009cbcaf8adea99fb1856f5b49777c3d3) gives a dual certificate for the exact unrestricted budget:

    P(m) = 46m     for odd m,
           46m+2   for even m,  m>=2.

This certificate does not need to simplify forbidden triples to pairs. It also enumerates the literal optimal banks at odd widths 3,5,7,9 as respectively **139808, 8521760, 538976288, 34393325600**. These are labeled physical subsets, not profiles, marked-slot orbits, or projected patterns in one template.

## Exact certificate

Use Shannon's all-live reduction: a dead segment requires at least 48m physical probes, which is worse than the witnesses below. For an all-live bank F is the mask of full segments. A column has no mark if both pairs are read, and otherwise one of its two phases is marked; a mark saves two probes. Along residues r modulo 16, keep the last eight ternary symbols in base three, and extend with phase-swapped closure. For each even–odd route pair R and window H of nine residues, forbid in either phase more than 1+|F intersect (R minus H)| marks on R intersect H. This is the exact segment-minimum criterion when F is the actual full mask.

Profiles with eight or more full segments have at most 8m marks, strictly below even the even-width witness. The other profiles have 905 dihedral representatives (reflection and rotation preserve the winding problem). Normalize each transfer edge by giving it weight 16 times its new mark indicator minus 9. Initialize the zero history at every phase, then propagate maximum path labels V until no inequality V(v)>=V(u)+w(u,v) fails. Every legal cyclic history is reachable from those histories: replace preceding symbols by zeros and append the eight symbols of the chosen history. This cannot violate an upper bound on marks. After the finite calculation verify every reachable edge inequality directly. The potentials are phase-swap invariant by construction, so any twisted closure gives total normalized weight <=0, or at most 9m marks.

If a twisted path has exactly 9m marks, every edge is tight. Join it with its phase-swapped copy; it lies in one strongly connected component of the tight digraph. In the replay only 28 representative masks have such nontrivial components containing a phase-0 history s and its swap J(s); there are 126 eligible s across the masks. In each relevant component give an edge phase bit 1 iff its start residue is 15. A consistent vertex coloring exists with these edge differences, and s and J(s) have opposite colors. The crossing parity is the block count modulo two. Thus equality is impossible at even m. This proves the sharp bounds at every width once the finite integer certificate is checked.

## Witnesses and literal counting

With full mask 85, take the block A=0000000121212121 and its swap J(A) (1 and 2 are the two marked phases). Start at history 4100. A goes to J(4100)=5740; J(A) goes back. The defect block D=0000000021212121 loops at 5740 and costs exactly one mark. Therefore concatenate (A J(A))^floor((m-1)/2) A and append D if m is even. Every cyclic nine-window uses one of the verified transitions or its phase swap. The script also verifies these witnesses directly in literal four-lane site coordinates through m=32.

For the counts, sum tight walks from s to J(s) of length 16m inside its component, but also retain the union of segment residues on which a mark has appeared. Require that union to be the entire complement of F. This forces the actual full mask to equal the declared mask, so there is no double count from a declared partial segment which in fact never loses a pair. Each literal bank fixes its own starting history, the swap of its final eight symbols. Finally multiply by the dihedral orbit size of F. Twelve canonical masks contribute to the printed odd-width counts.

## Replay

The queue performs 3,431,364 total pop steps. The final tight graphs contain 3,018,520 edges in aggregate; all certificate checks use integers. In a standard JS runtime the counters are exact BigInts.

```js
const W=6561,N=16*W, pop=new Uint8Array(512), pp=new Uint16Array(W), nn=new Uint16Array(W);
for(let i=1;i<512;i++)pop[i]=pop[i>>1]+(i&1);
for(let i=1;i<W;i++){pp[i]=(pp[(i/3)|0]<<1)|(i%3===1);nn[i]=(nn[(i/3)|0]<<1)|(i%3===2);}
const masks=Array.from({length:16},(_,s)=>Array.from({length:16},(_,j)=>{
 const e=2*(j>>2),o=2*(j&3)+1,R=(1<<e)|(1<<o)|(1<<(e+8))|(1<<(o+8));let a=0,h=0;
 for(let k=0;k<9;k++){const b=1<<((s+k)&15);if(R&b)a|=1<<(8-k),h|=b;}
 return [R,a,h];
}));
function allow(F){
 const A=[];
 for(let r=0;r<16;r++){
  const row=new Uint8Array(512).fill(1), cs=[];
  for(const [R,a,h] of masks[(r+8)&15]){
    const z=F&(R^h), f=1+pop[z&511]+pop[z>>9];
    if(f<pop[a])cs.push([a,f]);
  }
  for(let b=0;b<512;b++)for(const [a,f] of cs)if(pop[a&b]>f){row[b]=0;break;}
  A.push(row);
 }
 return A;
}
function canonical(F){
 for(let u of [F,Array.from({length:16},(_,i)=>(F>>i&1)<<(15-i)).reduce((a,b)=>a|b)])for(let r=0;r<16;r++){
  if(u<F)return false;u=((u<<1)|(u>>15))&65535;
 }
 return true;
}
const profiles=[];
for(let F=0;F<65536;F++)if(pop[F&511]+pop[F>>9]<=7&&canonical(F))profiles.push(F);
function potential(F){
 const A=allow(F),V=new Int16Array(N).fill(-30000),Q=new Int32Array(N),inq=new Uint8Array(N);
 let h=0,t=0,k=0,reps=0,max=0;
 for(let r=0;r<16;r++){V[r*W]=0;Q[t++]=r*W;inq[r*W]=1;k++;}
 while(k){
   const u=Q[h];h=(h+1)%N;k--;inq[u]=0;reps++;
   const r=(u/W)|0,s=u-r*W,p=pp[s]<<1,n=nn[s]<<1, dst=((r+1)&15)*W+(s*3%W),allow=A[r];
   for(let j=0;j<3;j++){
     if(j&&(F>>r&1))break;
     if(!allow[p|(j===1)]||!allow[n|(j===2)])continue;
     const v=dst+j,w=V[u]+(j?7:-9);
     if(w<=V[v])continue;
     V[v]=w;if(w>max)max=w;
     if(max>2000)throw Error([F,"Large positive walk",reps]);
     if(!inq[v]){inq[v]=1;Q[t]=v;t=(t+1)%N;k++;}
   }
 }
 const out=new Int32Array(3*N).fill(-1), rev=new Int32Array(3*N).fill(-1), deg=new Uint8Array(N), indeg=new Uint8Array(N);
 let tight=0;
 for(let u=0;u<N;u++)if(V[u]>-30000){
   const r=(u/W)|0,s=u-r*W,p=pp[s]<<1,n=nn[s]<<1,dst=((r+1)&15)*W+(s*3%W),al=A[r];
   for(let j=0;j<3;j++){
     if(j&&(F>>r&1))break;
     if(!al[p|(j===1)]||!al[n|(j===2)])continue;
     const v=dst+j,w=V[u]+(j?7:-9);
     if(V[v]<w)throw Error("dual not feasible");
     if(V[v]===w){out[3*u+deg[u]++]=v;rev[3*v+indeg[v]++]=u;tight++;}
   }
 }
 const seen=new Uint8Array(N),done=[],stack=[];
 for(let i=0;i<N;i++)if(deg[i]&&!seen[i]){
   seen[i]=1;stack.push(i);
   while(stack.length){
     const u=stack.at(-1);let p=seen[u]-1;
     if(p===deg[u]){done.push(u);stack.pop();continue;}
     seen[u]++;const v=out[3*u+p];if(!seen[v]){seen[v]=1;stack.push(v);}
   }
 }
 const comp=new Int32Array(N).fill(-1),size=[];
 for(let j=done.length-1;j>=0;j--){
   const i=done[j];if(comp[i]>=0)continue;const h=size.length;comp[i]=h;stack.push(i);let n=0;
   while(stack.length){const u=stack.pop();n++;for(let p=0;p<indeg[u];p++){const v=rev[3*u+p];if(comp[v]<0){comp[v]=h;stack.push(v);}}}
   size.push(n);
 }
 const par=new Int8Array(N).fill(-1),ambig=new Uint8Array(size.length), rel=[];
 for(let i=0;i<W;i++)if(comp[i]>=0&&size[comp[i]]>1&&comp[i]===comp[J[i]]){
   if(V[i]!==V[J[i]])throw Error("asymmetric potential");
   if(par[i]<0){
     par[i]=0;stack.push(i);
     while(stack.length){
       const u=stack.pop(),v0=3*u,e=((u/W)|0)===15;
       for(let p=0;p<deg[u];p++){
         const v=out[v0+p];if(comp[v]!==comp[u])continue;
         const x=par[u]^e;if(par[v]<0){par[v]=x;stack.push(v);}else if(par[v]!==x)ambig[comp[u]]=1;
       }
     }
   }
   rel.push([i,J[i],size[comp[i]],par[i]^par[J[i]],ambig[comp[i]]]);
 }
 const counts=[0n,0n,0n,0n];
 for(const [s,t] of rel){
   let M=new Map([[s*65536,1n]]),maskAll=65535^F;
   for(let step=0;step<144;step++){
     const next=new Map(),bit=1<<(step&15);
     for(const [key,count] of M){
       const u=Math.floor(key/65536),mask=key&65535;
       for(let j=0;j<deg[u];j++){
         const v=out[3*u+j];if(comp[v]!==comp[s])continue;
         const mask2=mask|((v%W)%3?bit:0),k=v*65536+mask2;
         next.set(k,(next.get(k)||0n)+count);
       }
     }
     M=next;
     if(step===47||step===79||step===111||step===143)counts[(step-47)/32]+=M.get(t*65536+maskAll)||0n;
   }
 }
 return [reps,max,tight,rel,counts];
}
const J=Array(W).fill(0); for(let i=1;i<W;i++)J[i]=3*J[(i/3)|0]+(i%3===0?0:3-i%3);
const result={profiles:profiles.length,edges:0,max:0,hist:{},cases:[],tight:0,counts:[]};
for(const F of profiles){const [r,m,tight,rel,counts]=potential(F);if(counts.some(x=>x))result.counts.push([F,counts]);result.tight+=tight;if(rel.length)result.cases.push([F,rel]);result.edges+=r;result.max=Math.max(result.max,m);result.hist[m]=(result.hist[m]||0)+1;}
const total=[0n,0n,0n,0n];
for(const [F,counts] of result.counts){
 const orbit=new Set();
 for(let x of [F,Array.from({length:16},(_,i)=>(F>>i&1)<<(15-i)).reduce((a,b)=>a|b)])for(let j=0;j<16;j++){orbit.add(x);x=((x<<1)|(x>>15))&65535;}
 counts.forEach((n,i)=>total[i]+=BigInt(orbit.size)*n);
}
console.log({nonemptyCanonical:result.counts.length,counts:total.map(String)});
const rel=result.cases.flatMap(([,r])=>r);
if(result.profiles!==905||result.cases.length!==28||rel.some(x=>x[3]!==1||x[4]))throw Error("parity certificate failed");
console.log({profiles:result.profiles, processed:result.edges, potentialMax:result.max,tight:result.tight, criticalProfiles:result.cases.length, relevantStarts:rel.length});
const Aword="0000000121212121",Dword="0000000021212121", flip=s=>s.replace(/[12]/g,x=>x==="1"?"2":"1");
for(let m=2;m<=32;m++){
 const L=16*m,N=4*L;
 let word=(Aword+flip(Aword)).repeat(Math.floor((m-1)/2))+Aword;
 if(m%2===0)word+=Dword;
 if(word.length!==L)throw Error("bad length");
 const bank=Array.from({length:N},(_,i)=>{
    const z=+word[i%L], lane=Math.floor(i/L)%2;
    return z===0||z!==lane+1;
 });
 if(bank.filter(Boolean).length!==46*m+(m%2?0:2))throw Error("bad cost");
 let answer=Infinity;
 for(let t=0;t<2*L;t++){
   const has=i=>bank[i]&&(i-t+N)%N>=9;
   const seg=Array.from({length:16},(_,r)=>{
     let v=2;
     for(let i=r;i<L;i+=16)v=Math.min(v,+(has(i)&&has(i+2*L))+(has(i+L)&&has(i+3*L)));
     return v;
   });
   for(let i=0;i<8;i+=2)for(let j=1;j<8;j+=2)answer=Math.min(answer,seg[i]+seg[i+8]+seg[j]+seg[j+8]);
 }
 if(answer!==3)throw Error([m,answer]);
}
console.log("literal witnesses pass at every m=2..32");
```
