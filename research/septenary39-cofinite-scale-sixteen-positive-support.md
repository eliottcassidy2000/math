# An invariant scale-16 bank already carries an unrestricted signed scale-one lift

The [cofinite construction](https://github.com/eliottcassidy2000/math/blob/9a46cb18fd61f8d29a7668fefe4239618e93bd23/research/septenary39-unrestricted-scales-cofinite-positive-support.md) used a positive invariant bank at scale 188 on 980 distinct columns of the septenary triple-transport matrix. A single positive invariant **scale-16** bank on **508** distinct columns already has full binary rank 429. See the orbit coefficients and standalone check below. Multiplicities are allowed; this does not solve width 39.

Since rational rank is at most 429, the support's column lattice has no 2-primary torsion in its saturation quotient. The positive bank has image 16D, so D itself has a signed integral representation on this support. A multiple of the bank absorbs the negative coefficients. In particular choose any supported signed solution z of Az=D and N sufficiently large that Nx+rz is nonnegative for each r in {-7,-6,…,8}. This gives sixteen consecutive feasible scales 16N−7 through 16N+8 without introducing any new support. Adding copies of x gives every scale thereafter.

Within this *full-rank-support method restricted to invariant seed banks*, scale 16 is first: invariant feasibility forces a positive multiple of four at least eight, and enumerating invariant lifts gives 12 at scale eight (maximum support rank 310) and 228 at scale twelve (maximum 421). At scale sixteen the exhaustive orbit search gives 1,842 banks; the least support size with full binary rank is 508. To replay that census, use [Littlewood’s exact orbit enumeration](https://github.com/eliottcassidy2000/math/blob/ca343eb82eeaab48f143e43f200b8b5e88fbf623/research/littlewood-septenary39-outside-all-minimum-invariant-lifts.md), call liftCounts at demands 8D,12D,16D, and rank the union of orbits with positive multiplicity for each returned solution. Smaller ranks do not by themselves rule out an individual signed lift of D on these smaller supports.

## Standalone certificate for 16 and 508
```js


const V=[1,2,3,4,5,6,7], T=[];
const dot=(x,y)=>{let z=x&y;z^=z>>2;z^=z>>1;return z&1;};
const idx=A=>A.reduce((n,x)=>n|1<<(x-1),0);
for(const a of V)for(const b of V)for(const c of V)if(a<b&&b<c)T.push([a,b,c]);
const ID=new Map(T.map((S,i)=>[idx(S),i]));
const desired=new Uint8Array(35*35).fill(1);
for(const [j,S] of T.entries()){
 if(!(S[0]^S[1]^S[2])){
  const u=V.find(x=>S.every(y=>!dot(x,y)));
  for(const [k,R] of T.entries())if(!R.includes(u)&&!(R[0]^R[1]^R[2]))desired[35*j+k]++;
 }else{
  const L=Array.from({length:4},()=>[]);
  for(const v of V)L[S.filter(i=>!dot(i,v)).length].push(v);
  desired[35*j+ID.get(idx(L[2]))]++;
  for(const a of L[1])for(const b of L[1])if(a<b)desired[35*j+ID.get(idx([L[0][0],a,b]))]++;
 }
}

const perms=[];function perm(R,A){if(!A.length){perms.push(R);return;}for(const x of A)perm([...R,x],A.filter(y=>y!==x));}perm([],V);
const cells=P=>T.map((S,j)=>35*j+ID.get(idx(S.map(x=>P[x-1]))));

const bas=perms.filter(P=>V.every(i=>((i&1?P[0]:0)^(i&2?P[1]:0)^(i&4?P[3]:0))===P[i-1]));
const GA=bas.map(P=>[V.map(i=>P.indexOf(i)+1),V.map(x=>V.find(y=>V.every(z=>dot(y,P[z-1])===dot(x,z))))]);
const orbit=key=>GA.map(([gi,gt])=>gi.map(i=>gt[Number(key[i-1])-1]));
const bit=Array.from({length:1225},(_,i)=>1n<<BigInt(i));
function rank(set){
 let cols=set.map(cells).map(ar=>ar.reduce((s,i)=>s|bit[i],0n));let rank=0;
 for(let i=0;i<1225;i++){let j=rank;while(j<cols.length && !(cols[j]&bit[i]))j++;
 if(j===cols.length)continue;
 [cols[j],cols[rank]]=[cols[rank],cols[j]];
 for(let k=rank+1;k<cols.length;k++)if(cols[k]&bit[i])cols[k]^=cols[rank];rank++;
 }return rank;
}

function tally(table,m){
 const n=new Uint32Array(1225);
 for(const [key,w,div] of table){
   const O=new Map(orbit(key).map(v=>[v.join(""),v]));
   const weight=w*div/O.size;
   if(!Number.isInteger(weight)||weight<=0)throw Error("orbit weight");
   for(const P of O.values())for(const i of cells(P))n[i]+=weight;
 }
 if(n.some((v,i)=>v!==m*desired[i]))throw Error("target scale "+m);
}

const W=[["1342756",1],["2143576",2],["1234657",3],["1243657",1],["1275463",1],["1543276",1],["1257634",1],["1237654",1],["1367452",2]];
tally(W.map(([k,m])=>[k,m*new Set(orbit(k).map(v=>v.join(""))).size,1]),16);
const support=new Map(W.flatMap(([k])=>orbit(k).map(v=>[v.join(""),v])));
if(support.size!==508||rank([...support.values()])!==429)throw Error("small seed");

```
