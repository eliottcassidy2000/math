# Close the endpoint edge before sifting three extremal prime runs

For three consecutive-prime 68-gap runs in the alphabet {2,6,10,14}, their first-to-last start separation is at least **357,019,817,322**. This extends [the 200-billion exclusion](https://github.com/eliottcassidy2000/math/blob/004daa2b6133048c74ebd0680aad044302a22e7f/research/euclid-gilbreath-cap-seven-three-extremal-run-spacing.md#extended-cutoff-200-billion), with no sharpness or occurrence claim.

Reuse the [six phases and 3,904-word bank](https://github.com/eliottcassidy2000/math/blob/a2c871ffeffd5e81de3fa369fbff61ef8f7bde9e/research/littlewood-gilbreath-cap-seven-sharp-two-extremal-run-spacing.md). Instead of feeding every pair-path into the joint sieve, close the triangle: for placements (i,j,k) and (j,l,r), the endpoint pair (i,l,k+r) must also have a nonempty pair list, and it must keep **exactly** the word choices used on the two adjacent links. This leaves **75** placements with all three pair lists nonempty and **42** with at least one named word triangle. There are **1,215,328** such triangles in total, and every one fails the shared-phase sieve through 207. Triangle closure is cheaper than full gluing but is not a replacement for it.

All counters needed are ≤1600 for spans strictly below 1601M−(cmax−cmin) with M=223092870 and cmax−cmin=151867548. This truncation applies to the endpoint pair as well as the two adjacent pairs: any counter ≥1601 implies physical separation at least the cutoff. The small-start scan to 207 from the earlier proof still applies. A passing triple at this limit would not on its own certify an actual prime run.

## Exact replay
Set R=phases(frontier()) using the pinned pair proof. The following is the expanded triple join from the 200-billion proof, with endpoint closure added. Its internal adjacent-pair range slightly exceeds the guaranteed cutoff; results above the cutoff are not used, as those can lack endpoint data.
```js
function trip(R,kmax=130,triplim=1000){
const M=223092870,mod=(x,p)=>(x%p+p)%p,Pr=[];for(let p=2;p<=207;p++)if(Pr.every(q=>p%q))Pr.push(p);
const P=Pr.filter(p=>p>23),F=P.map(p=>(1n<<BigInt(p))-1n);
const masks=R.map(([x,W])=>W.map(({w,a})=>P.map((p,t)=>{let m=F[t];for(const d of a)m&=~(1n<<BigInt((x+d)%p));return m;})));
function rot(x,s,j){return s?(x<<s&F[j])|(x>>(BigInt(P[j])-s)):x;}
const filt=masks.map(A=>{const S=new Map();for(let i=0;i<A.length;i++){const a=A[i],k=a[0]+"/"+a[1];if(!S.has(k))S.set(k,[a[0],a[1],[]]);S.get(k)[2].push(i);}return [...S.values()];});
const C=[],D=8254436182,cutoff=kmax*M-(R[5][0]-R[0][0])+D;
for(let i=0;i<6;i++)for(let j=0;j<6;j++)for(let k=0;k<=kmax;k++){const val=R[j][0]+k*M-R[i][0];if(val<D)continue;const sc=P.map(p=>BigInt(k*M%p));const passing=filt[i].flatMap(a=>filt[j].filter(b=>(a[0]&rot(b[0],sc[0],0))&&(a[1]&rot(b[1],sc[1],1))).map(b=>[a[2],b[2]])); if(!passing.length)continue;
const B=masks[j].map(a=>a.slice(0,32).map((x,t)=>rot(x,sc[t],t)));
const links=[];const pc=P.filter(p=>p<=137).length;for(const [H,T] of passing)for(const h of H){const a=masks[i][h];for(const t of T){const b=B[t];let q=2;while(q<pc&&a[q]&b[q])q++;if(q===pc)links.push([h,t]);}}
if(links.length)C.push({val,i,j,k,links});
}
C.sort((a,b)=>a.val-b.val);
const pairMap=new Map(C.map(p=>[p.i+','+p.j+','+p.k,p])); const combos=[];
for(const a of C)for(const b of C)if(a.j===b.i)if(a.val+b.val<cutoff)combos.push([a.val+b.val,a,b]);
combos.sort((a,b)=>a[0]-b[0]);const out=[];
let triangle=0,triangleWords=0,pairPlacements=0, cheapest=null; for(const [gap,a,b] of combos.slice(0,triplim)){ 
const C=pairMap.get(a.i+','+b.j+','+(a.k+b.k)); if(!C)continue; pairPlacements++; const max=R[b.j][1].length; const endpoint=new Uint8Array(R[a.i][1].length*max);for(const [u,v] of C.links)endpoint[u*max+v]=1; 
const ax=P.map(p=>BigInt(a.k*M%p)), bx=P.map(p=>BigInt((a.k+b.k)*M%p));
const mid=new Map();for(const [j,z] of b.links){if(!mid.has(j))mid.set(j,[]);mid.get(j).push(z);}
let n=0,poss=0,wit=null;const BB=masks[a.j].map(a=>a.map((x,t)=>rot(x,ax[t],t))),ZZ=masks[b.j].map(a=>a.map((x,t)=>rot(x,bx[t],t)));
for(const [i,j] of a.links)for(const z of mid.get(j)??[]){if(!endpoint[i*max+z])continue; poss++; const A=masks[a.i][i],B=BB[j],Z=ZZ[z];let h=0;while(h<P.length&&(A[h]&B[h]&Z[h]))h++;if(h===P.length){n++;if(!wit)wit=[R[a.i][1][i].w,R[a.j][1][j].w,R[b.j][1][z].w];}}
out.push([gap,[a.val,b.val],[a.i,a.j,b.j],[a.k,b.k],poss,n,wit]);
if(poss){triangle++; triangleWords+=poss;} if(n&&cheapest===null)cheapest=gap;
}
return {cutoff,places:combos.length,pairPlacements,triangle,triangleWords,cheapest,pairs:C.slice(0,20).map(a=>[a.val,a.i,a.j,a.k,a.links.length]),out};
}

const Q=trip(R,1600,1e7);
const B=1601*223092870-(187479911-35612363), V=Q.out.filter(x=>x[0]<B);
if(B!==357019817322 || V.length!==75 ||
   V.filter(x=>x[4]).length!==42 ||
   V.reduce((n,x)=>n+x[4],0)!==1215328 ||
   V.some(x=>x[5]))throw Error("endpoint closure certificate");
```

The same distinction appears in the [named tournament extension checks](https://github.com/eliottcassidy2000/math/blob/5cf1fe72f40ff3ff4e0ae32f6d065a9653b705ee/research/bsd-quaternion-all-mixed-distances-sharp-paired-extension.md): adding the third overlap test sharpens the legal labeled family, but local labels alone do not certify the existence of one shared global witness.
