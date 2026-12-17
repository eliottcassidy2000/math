# Fixed-length toggle and waiver minima coincide on the eleven-wheel

The [joint finite-run frontier](https://github.com/eliottcassidy2000/math/blob/0c1aaae40806b0454b692836f70d6e6ede73bcb5) over all interval lengths has genuine tradeoffs. **At every prescribed length L, however, one physical run simultaneously attains both the toggle minimum and the waiver minimum.** This holds for every L≥0 and each of the 728 feasible intercepts for the four-checkpoint guard (p−1,…,p+2). The tradeoffs come from choosing *different lengths*, not from competing costs at a fixed length. The 28 pointwise-safe but physically infeasible intercepts do not enter this statement.

Let t,w be the minimum lap costs, and call (x_L,y_L) the common optimum deficit pair, with x_L=tL−11T and y_L=wL−11W. For L smaller than the onset in the table, both costs can be zero, so (x_L,y_L)=(tL,wL). At and after onset, read the pair at index (L−onset) mod 11 from its row. Thus the actual optimal costs obey (T_(L+11),W_(L+11))=(T_L+t,W_L+w) from the indicated onset. The last-but-one column is the latest certified full named-state repeat onset within the class, not the smaller onset of the projected optimum.

| First intercept | Intercepts | Onset | Full-state repeat by | Optimum deficit pairs, starting at onset |
|---:|---:|---:|---:|---|
| 86 | 168 | 4 | 10 | 8/4, 10/5, 12/6, 14/7, 16/8, 18/9, 9/10, 11/11, 13/12, 15/13, 17/3 |
| 176 | 168 | 5 | 10 | 10/5, 12/6, 14/7, 16/8, 18/9, 9/10, 11/11, 13/12, 15/2, 17/3, 19/4 |
| 761 | 168 | 5 | 10 | 10/5, 12/6, 14/7, 16/8, 18/9, 9/10, 11/11, 13/1, 15/2, 17/3, 19/4 |
| 1031 | 28 | 8 | 8 | 32/16, 36/18, 18/20, 22/22, 26/2, 30/4, 34/6, 38/8, 42/10, 46/12, 50/14 |
| 1151 | 168 | 4 | 10 | 8/4, 10/5, 12/6, 14/7, 16/8, 18/9, 9/10, 11/11, 13/12, 15/2, 17/3 |
| 2006 | 28 | 4 | 4 | 16/12, 20/15, 24/18, 28/21, 32/24, 36/27, 18/19, 22/22, 26/14, 30/17, 34/20 |

For example at b=1031, L=7 and L=18 share a residue but have deficits (28,14) and (50,14) respectively. The table both recovers [Euler's mixed-bound equality lengths](https://github.com/eliottcassidy2000/math/blob/eea7c62bfd9f0b665d240c6b5fc9adc6d407e92d/research/gilbreath-eleven-joint-deficit-equality-lengths.md) and gives exact costs at every other horizon.

## Why a finite test covers unbounded L

At a fixed length retain the full Pareto list at each named phase/palette state. Initialize (0,0) at all safe states at length zero, transfer the centered two-cost labels, and prune dominated pairs only at the same named state. The entire family of lists evolves deterministically. If two such families are equal, all their future iterates agree, so repeating only the *global* optimum is not used as a certificate. Here the full named-state family repeats with exact period eleven by step ten for all feasible profiles. Direct checks of the below-onset intervals then give the smaller output onsets in the table. Every projected list, including those before the full-state repeat, is a singleton, hence the same run really minimizes both costs.

The 756 pointwise-safe intercepts give 60 named phase profiles; four of the profiles have no physical closed walk and the other 56 account for all 728 feasible intercepts. The replay verifies the full-state repeat, the six weighted classes, and the complete induction base. It concerns modular wheel schedules, not true prime arrays.

```js
const solve=()=>{
const replay=()=>{
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],Q=15015;
const norm=x=>((x%Q)+Q)%Q;
const shifts=[];
for(let s=0;s<Q;s++){
 if(!D.every(d=>P.some(p=>(s+d)%p===0)))continue;
 const A=D.reduce((m,d,i)=>m|(P.slice(0,4).some(p=>(s+d)%p===0)?1<<i:0),0);
 const B=N.reduce((m,d,i)=>m|(P.some(p=>(s+d)%p===0)?1<<i:0),0);
 shifts.push([s,A,B]);
}
const f=Array.from({length:Q},(_,j)=>norm(norm(j*j)**2+3*j));
const E=Array.from({length:256},(_,e)=>e).filter(e=>!(e&(e>>4)&15));
const banks=E.map(e=>shifts.filter(([s,a,b])=>(a&(255^e))===(255^e)&&(b&e)===e).map(x=>x[0]));
const adj=E.map((e,i)=>E.map((x,j)=>[x^e,j]).filter(([x])=>x===0||(x&(x-1))===0).map(x=>x[1]));

const d=11,R=new Uint16Array(Q);
for(let j=0;j<Q;j++)R[f[j]]|=1<<(j%d);
const U=(1<<d)-1,B=[];
for(let b=0;b<Q;b++){const M=banks.map(B=>B.reduce((m,s)=>m|R[norm(s-b)],0)); if(!M.reduce((x,y)=>x&y,U))B.push([b,M]);}

const multiplicities=new Map();for(const [b,M] of B){const k=M.join(),z=multiplicities.get(k);if(z)z[1]++;else multiplicities.set(k,[b,1]);}const ex=[...multiplicities.values()];
const data=[];
function ins(A,x,y){if(A.some(v=>v[0]>=x&&v[1]>=y))return false;
for(let j=A.length-1;j>=0;j--)if(A[j][0]<=x&&A[j][1]<=y)A.splice(j,1);
A.push([x,y]);return true;}
for(let [b,count] of ex){let t,w;
 const M=B.find(z=>z[0]===b)[1];
 const G=Array.from({length:d},(_,p)=>[p-1,p,p+1,p+2].reduce((s,v)=>s|1<<((v+d)%d),0));
 const S=Array.from({length:d},(_,p)=>E.map((_,i)=>i).filter(v=>!(M[v]>>p&1)));
 const N=Array.from({length:d},(_,p)=>adj.map((L,v)=>L.filter(z=>!(M[z]>>p&1)).map(z=>[z,v===z?0:1,v===z||!((M[v]|M[z])&G[p])?0:1])));
 const base=[999,999], j0=S.reduce((m,r,i)=>r.length<S[m].length?i:m,0);
 for(const u of S[j0])for(let h=1;h<=2;h++){
 let x=new Int16Array(81);x.fill(999);x[u]=0;
 for(let k=1;k<=11;k++){const y=new Int16Array(81);y.fill(999);for(const v of S[(j0+k-1)%11])if(x[v]<999)for(const a of N[(j0+k)%11][v])y[a[0]]=Math.min(y[a[0]],x[v]+a[h]);x=y;}
 base[h-1]=Math.min(base[h-1],x[u]);}
 [t,w]=base;if(t===999)continue;
 const arcs=S.flatMap((a,p)=>a.flatMap(u=>N[(p+1)%11][u].map(([v,c,h])=>[81*p+u,81*((p+1)%11)+v,t-11*c,w-11*h])));
 let Z=Array.from({length:891},()=>[]);S.forEach((q,p)=>q.forEach(v=>Z[81*p+v].push([0,0])));
 const seen=new Map(),all=[], widths=[];
 let loop=null;for(let k=0;k<=220;k++){
  for(const v of Z)v.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
  const key=JSON.stringify(Z);if(seen.has(key)){loop=[seen.get(key),k-seen.get(key)];break;}seen.set(key,k);
  const P=[];let nodes=0;for(const q of Z){nodes+=q.length;for(const [a,c]of q)ins(P,a,c);}P.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);all.push(P);widths.push(nodes);
  const X=Array.from({length:891},()=>[]);for(const [u,v,a,c]of arcs)for(const [x,y] of Z[u])ins(X[v],x+a,y+c);Z=X;
 }
 const period=11,start=loop?all.findIndex((v,i)=>all.slice(i).every((p,j)=>i+j+period>=all.length||JSON.stringify(p)===JSON.stringify(all[i+j+period]))):null;
 data.push({b,count,loop,start,peak:Math.max(...widths),late:all.slice(start,start+period),early:all.slice(0,start)});
}const keys={};
for(const z of data){const k=JSON.stringify([z.start,z.early,z.late]);let e=keys[k];if(!e)keys[k]=[z.b,z.count,z.loop[0]];else{e[1]+=z.count;e[2]=Math.max(e[2],z.loop[0]);}}
return {keys,data,allSingle:data.every(z=>[...z.early,...z.late].every(P=>P.length===1)),loopMax:Math.max(...data.map(z=>z.loop[0]))};};return replay();};
const out=solve();
const expected={"[4,[[[0,0]],[[2,1]],[[4,2]],[[6,3]]],[[[8,4]],[[10,5]],[[12,6]],[[14,7]],[[16,8]],[[18,9]],[[9,10]],[[11,11]],[[13,12]],[[15,13]],[[17,3]]]]":[86,168,10],"[5,[[[0,0]],[[2,1]],[[4,2]],[[6,3]],[[8,4]]],[[[10,5]],[[12,6]],[[14,7]],[[16,8]],[[18,9]],[[9,10]],[[11,11]],[[13,12]],[[15,2]],[[17,3]],[[19,4]]]]":[176,168,10],"[5,[[[0,0]],[[2,1]],[[4,2]],[[6,3]],[[8,4]]],[[[10,5]],[[12,6]],[[14,7]],[[16,8]],[[18,9]],[[9,10]],[[11,11]],[[13,1]],[[15,2]],[[17,3]],[[19,4]]]]":[761,168,10],"[8,[[[0,0]],[[4,2]],[[8,4]],[[12,6]],[[16,8]],[[20,10]],[[24,12]],[[28,14]]],[[[32,16]],[[36,18]],[[18,20]],[[22,22]],[[26,2]],[[30,4]],[[34,6]],[[38,8]],[[42,10]],[[46,12]],[[50,14]]]]":[1031,28,8],"[4,[[[0,0]],[[2,1]],[[4,2]],[[6,3]]],[[[8,4]],[[10,5]],[[12,6]],[[14,7]],[[16,8]],[[18,9]],[[9,10]],[[11,11]],[[13,12]],[[15,2]],[[17,3]]]]":[1151,168,10],"[4,[[[0,0]],[[4,3]],[[8,6]],[[12,9]]],[[[16,12]],[[20,15]],[[24,18]],[[28,21]],[[32,24]],[[36,27]],[[18,19]],[[22,22]],[[26,14]],[[30,17]],[[34,20]]]]":[2006,28,4]};
if(JSON.stringify(out.keys)!==JSON.stringify(expected)|| !out.allSingle ||
 out.data.length!==56 || out.loopMax!==10 ||
 out.data.some(z=>z.loop[1]!==11))throw Error("fixed-length period and joint minima");
```
