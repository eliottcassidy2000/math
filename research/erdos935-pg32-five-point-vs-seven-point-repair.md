# Five-point versus seven-point repair prices on two projective planes

The [single-layer generating theorem](https://github.com/eliottcassidy2000/math/blob/1fe2ae02062b760fa3e356a3fd7d072ab9cb4875/research/hardy-erdos935-projective-plane-one-support-layer-smith.md) does not imply comparable prices. On both named PG(2,3) banks, five-point supports generate the whole quotient, but the cheapest five-only repair of the displayed arithmetic demand is far more expensive than the unrestricted one. The first bank is [101–163](https://github.com/eliottcassidy2000/math/blob/bfdaa438d246341009515f9c61208820746a2b0c/research/riemann-erdos935-pg32-smith-repair-exact-premium.md); the second is [1009–1087](https://github.com/eliottcassidy2000/math/blob/efcb68b20c6ad553d0cb0922e1d700c6f5cb4ff7/research/littlewood-erdos935-projective-plane-three-exact-grid-repair.md).

| Bank | Five-only price | Seven-only / unrestricted price for this demand | Ratio, approx. |
|---|---:|---:|---:|
| 101–163 | 14,544,126,934,648,906 | 507,948,608,206 | 28,633 |
| 1009–1087 | 148,344,501,273,872,308,649,550 | 129,751,340,483,465,070 | 1,143,298 |

Prices are expressed in the same twelvefold cleared units within each row; they are not directly comparable across the rows. Both five-point shortest walks use 13 moves. Their lifted original line masses are nonnegative integers, and one surplus unit costs more than either walk, so these are sharp restricted-cover prices, not merely lower bounds.

### The separation holds for all nonzero states; universal seven-point optimality does not

Even the cheapest five-point move costs more than the maximum seven-only distance on its bank. Therefore for every nonzero signature the five-only price divided by the seven-only price is more than 1139 on the first bank and 4477 on the second. This comparison refers to quotient distances, so the arbitrary-target interpretation as an integral cover also requires enough line-mass room.

On the first bank, [seven is optimal throughout](https://github.com/eliottcassidy2000/math/blob/1dfffde3860bbcc03e87ea156c14e2a0053dc77d/research/erdos935-pg32-seven-support-universal-repair-diameter.md). On the second, allowing the other weights strictly improves **990 of 2,916 states**. Its weighted diameter drops from 375,876,417,897,260,426 to 335,704,622,097,989,980. For the signature with coordinate index 116 (the six ternary digits stored little-endian, then 729 times its mod-four coordinate), the price drops from 279,731,184,499,645,872 to 59,708,165,855,677,980; this is the greatest additive improvement. The original target is unchanged, so that target alone does not detect failure of universal seven-point optimality.

### Exact replay

The routine generates legal support prices using the common projective-plane line model, computes distances on its 2916 signatures, and lifts the named demand. It returns the whole distance vector to verify the all-state comparison.

```js
function compute(P) {
const R=P.reduce((x,y)=>x*y,1n);
let V=[];for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++){let x=[a,b,c];if(x.find(y=>y)!==1)continue;V.push(x);}
const L=V.map(x=>V.map((y,j)=>x.reduce((s,t,k)=>s+t*y[k],0)%3===0?j:-1).filter(j=>j>=0));
const costs=L.map(l=>R+P.reduce((z,p,j)=>l.includes(j)?z:z*p,1n));
const sum=costs.reduce((x,y)=>x+y,0n),Y=P.map((_,j)=>4n*costs.reduce((s,c,i)=>L[i].includes(j)?s+c:s,0n)-sum);
const A=L.map(l=>P.map((_,i)=>+l.includes(i))),piv=[];
let row=0;for(let i=0;i<13;i++){let j=A.findIndex((a,k)=>k>=row&&a[i]);if(j<0)continue;
[A[j],A[row]]=[A[row],A[j]];if(A[row][i]===2)A[row]=A[row].map(a=>2*a%3);
for(let k=0;k<13;k++)if(k!==row){let t=A[k][i];A[k]=A[k].map((a,j)=>(a+6-t*A[row][j])%3);}
piv.push(i);row++;}
const B=P.map((_,p)=>p).filter(p=>!piv.includes(p)).map(p=>P.map((_,i)=>i===p?1:piv.includes(i)?(3-A[piv.indexOf(i)][p])%3:0));
const out=Array.from({length:14},()=>[]);
for(let mask=1;mask<8192;mask++){
 let w=0,C=0n,o=1n;for(let i=0;i<13;i++)if(mask>>i&1){w++;C+=Y[i]}else{o*=P[i];}
 let j=C>12n*R?(C-12n*R+12n*o-1n)/(12n*o):1n;if(j<=0n)j=1n;
 while(j*o<R&&P.some((p,i)=>(mask>>i&1)&&j%p===0n))j++;
 if(j*o>=R)continue;
 let r=12n*(R+j*o)-C;
 let sig=B.map(b=>b.reduce((s,a,i)=>s+((mask>>i)&1)*a,0)%3);
 out[w].push({mask,r,sig});
}
const result=out.map((moves,w)=>{
 moves.sort((a,b)=>a.r===b.r?a.mask-b.mask:a.r<b.r?-1:1);let g=[],basis=[];
 for(let x of moves){let a=[...x.sig];for(let j=0;j<6;j++)if(a[j]&&basis[j]){let d=a[j];a=a.map((v,k)=>(v+6-d*basis[j][k])%3);}i:for(let j=0;j<6;j++)if(a[j]){basis[j]=a.map(v=>v*a[j]%3);g.push([x.mask,String(x.r)]);break i;}}
 let cyclic=w%2?4:w%4===2?2:1;
 return {w,n:moves.length,movesInZero:moves.filter(x=>x.r===0n).length,g,states:moves.length?3**g.length*cyclic:1,min:moves[0]?[moves[0].mask,String(moves[0].r)]:null};
});
return {result,out,B,L,Y,R};
}
function run(C,P,w) {
const {result,out,B,L,Y}=C(P);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const grid=P.reduce((a,p)=>a*(p-1n)/gcd(a,p-1n),1n), A=P.map(p=>grid/(p-1n)),sum=A.reduce((a,b)=>a+b,0n);
const encode=(a,w)=>a.reduce((s,x,i)=>s+x*3**i,0)+729*(w%4);
const target=encode(B.map(b=>Number(b.reduce((s,x,j)=>s+BigInt(x)*A[j],0n)%3n)),Number(sum%4n));
function add(a,b){let q=((Math.floor(a/729)+Math.floor(b/729))%4)*729;a%=729;b%=729;for(let i=1;i<729;i*=3){q+=((a%3+b%3)%3)*i;a=Math.floor(a/3);b=Math.floor(b/3);}return q;}
const E=new Map();
for(const {mask,r,sig} of (w?out[w]:out.flat())){const j=encode(sig,w||mask.toString(2).replace(/0/g,'').length),old=E.get(j);if(!old||r<old.r)E.set(j,{mask,r,j});}
const dist=Array(2916).fill(null),done=Array(2916).fill(false),prev=[];dist[0]=0n;
for(let i=0;i<2916;i++){let a=-1;for(let j=0;j<2916;j++)if(!done[j]&&dist[j]!==null&&(a<0||dist[j]<dist[a]))a=j;if(a<0)throw Error("unreachable");done[a]=true;
 for(const {r,j,mask} of E.values()){let b=add(a,j),c=dist[a]+r;if(dist[b]===null||c<dist[b]){dist[b]=c;prev[b]=[a,mask];}}}
const path=[];for(let x=target;x;){let [y,m]=prev[x];path.push(m);x=y;}
const Z=A.map((a,j)=>a-BigInt(path.filter(m=>(m>>j)&1).length)),s=Z.reduce((a,b)=>a+b,0n);
const lift=L.map(l=>4n*l.reduce((x,j)=>x+Z[j],0n)-s);
if(lift.some(x=>x<0n||x%12n))throw Error("lift");
const max=dist.reduce((a,b)=>a>b?a:b);
let other=out.flatMap((a,i)=>i===7?[]:a).filter(x=>x.r>0n);
return {w,grid:String(grid),target,cost:String(dist[target]),diameter:String(max),path,other:String(other.reduce((z,x)=>z<x.r?z:x.r,other[0].r)),min:null, allDist:dist.map(String),surplus:String(Y.reduce((a,b)=>a<b?a:b))};
}
const P1=[101n,103n,107n,109n,113n,127n,131n,137n,139n,149n,151n,157n,163n];
const P2=[1009n,1013n,1019n,1021n,1031n,1033n,1039n,1049n,1051n,1061n,1063n,1069n,1087n];
const a=[run(compute,P1,5),run(compute,P1,7)];
const b=[run(compute,P2,5),run(compute,P2,7),run(compute,P2,0)];
if(a[0].cost!=="14544126934648906"||a[1].cost!=="507948608206"
 ||b[0].cost!=="148344501273872308649550"||b[1].cost!=="129751340483465070"
 ||b[2].cost!==b[1].cost)throw Error("target prices");
const improvement=b[1].allDist.map((x,i)=>BigInt(x)-BigInt(b[2].allDist[i]));
if(improvement.filter(x=>x>0n).length!==990||improvement[116]!==220023018643967892n
 || improvement.some(x=>x<0n||x>improvement[116]))throw Error("all-state comparison");
```

These are exact bounds for repaired comparison LPs, not consecutive integers satisfying Erdős #935.
