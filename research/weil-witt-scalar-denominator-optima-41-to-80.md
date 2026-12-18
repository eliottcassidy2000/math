# Optimal scalar quartet denominator designs through 80 names

I reconstructed the optimum independently for all sizes 27–40 in [Riemann's concurrent extension](https://github.com/eliottcassidy2000/math/blob/a0af38b4dae37e7f0099ac026af486702b867b63/research/riemann-witt-optimal-scalar-denominator-banks-27-to-40.md), building on [the 13–26 certificates](https://github.com/eliottcassidy2000/abstract-structures/blob/2781f73691748f1b913b07a8d2e73bad1c6c3286/abstract-concepts/witt-optimal-cyclic-scalar-designs-13-26.md). The new independently verified range is **41–80**, with the pair-load floor attaining the universal optimum at every size. In particular the 64-name distance is 2521, and the 80-name distance is 4004. These correct up to 1260 and 2001 wrong *individual valuations*, respectively. That is not a bound on wrong whole-quartet reports.

Let D=C(n−2,2). If the chosen denominator matching contains the changed pair, a single-pair change affects two scalar returns on that quartet, otherwise one. Thus its scalar distance is D plus the denominator load of its pair. Pair loads average D/3. Every other difference has at least (n−3)² changed whole-quartet symbols by [the second-distance proof](https://github.com/eliottcassidy2000/math/blob/8d475de59912a31a575770dc92e8014a48b76499/research/heraclitus-signed-quartet-code-second-distance.md), strictly above D+floor(D/3) here. An isolated local pair collision gives the upper bound. The replay certifies that every load is floor(D/3) or ceil(D/3), hence the bank attains the bound.

## New results: n, exact distance, cyclic quartet orbits

```
41 988 2470
42 1040 2670
43 1093 2870
44 1148 3091
45 1204 3311
46 1261 3553
47 1320 3795
48 1380 4060
49 1441 4324
50 1504 4612
51 1568 4900
52 1633 5213
53 1700 5525
54 1768 5863
55 1837 6201
56 1908 6566
57 1980 6930
58 2053 7322
59 2128 7714
60 2204 8135
61 2281 8555
62 2360 9005
63 2440 9455
64 2521 9936
65 2604 10416
66 2688 10928
67 2773 11440
68 2860 11985
69 2948 12529
70 3037 13107
71 3128 13685
72 3220 14298
73 3313 14910
74 3408 15558
75 3504 16206
76 3601 16891
77 3700 17575
78 3800 18297
79 3901 19019
80 4004 19780
```

## Standalone generator and independent verifier

The generator visits only quartets whose smallest element is zero: all lexicographically first representatives have that form. It assigns digits only to matchings fixed by the actual orbit stabilizer. For the search, a full orbit contributes through its chord-length multiplicities; the half-circle distance has only n/2 physical pairs, not n. The verifier below then ignores those contributions and expands the translates explicitly. Using combinatorial indexing on sorted quadruples, it checks every physical quartet, repeated assignment from stabilizers, and every individual pair load; it verifies 25,540,866 physical quartet assignments over 27–80 (24,872,198 in the new range). The expected digests fingerprint this particular run; they are not substituted for the direct checks.

```js
const pairs=[[[0,1],[2,3]],[[0,2],[1,3]],[[0,3],[1,2]]];
const ord=(a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2]||a[3]-b[3];
const pairkey=(s)=>(s[0]<s[1]?s:[s[1],s[0]]).join(",");
const mk=(q,k)=>pairs[k].map(e=>pairkey(e.map(i=>q[i]))).sort().join("|");
const ch=(x,y,n)=>Math.min(Math.abs(x-y),n-Math.abs(x-y))-1;
function problem(n){
 const rows=[];
 for(let b=1;b<n;b++)for(let c=b+1;c<n;c++)for(let d=c+1;d<n;d++){
  const a=[0,b,c,d],z=a.map(h=>a.map(x=>(x+n-h)%n).sort((x,y)=>x-y));
  if(z.some(v=>ord(v,a)<0))continue;
  const stab=a.filter((_,i)=>ord(z[i],a)===0), choices=[];
  for(let k=0;k<3;k++){
   const z=mk(a,k);if(stab.some(h=>mk(a.map(x=>(x+n-h)%n),k)!==z))continue;
   const size=n/stab.length, coeff=new Map();
   for(const [i,j] of pairs[k]){const r=ch(a[i],a[j],n),c=size/(2*(r+1)===n?n/2:n);coeff.set(r,(coeff.get(r)||0)+c);}
   if([...coeff.values()].some(x=>!Number.isInteger(x)))throw Error("fractional orbit coeff");
   choices.push({k,coeff:[...coeff]});
  }
  if(!choices.length)throw Error("no invariant pairing");
  rows.push(choices);
 }
 return rows;
}
function solve(n){
 const rows=problem(n),m=Math.floor(n/2),D=(n-2)*(n-3)/2, low=Math.floor(D/3), high=Math.ceil(D/3);
 const w=Array.from({length:m},(_,j)=>j===m-1&&n%2===0?1:2);
 let seed=(0xbeef+579*n)>>>0;
 const rand=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)/4294967296;};
 const f=(x,i)=>w[i]*(Math.max(0,low-x)**2+Math.max(0,x-high)**2);
 const act=rows.map((_,i)=>i).filter(i=>rows[i].length>1);
 let best=Infinity;
 for(let trial=0;trial<16;trial++){
  const select=rows.map(r=>Math.floor(rand()*r.length)), A=Array(m).fill(0);
  for(let i=0;i<rows.length;i++)for(const [j,x] of rows[i][select[i]].coeff)A[j]+=x;
  let score=A.reduce((s,x,i)=>s+f(x,i),0);
  for(let it=0;it<900000&&score>0;it++){
   const i=act[Math.floor(rand()*act.length)],p=select[i],q=(p+1+Math.floor(rand()*(rows[i].length-1)))%rows[i].length, c=rows[i][p],d=rows[i][q];
   let delta=0;
   for(const [j,x] of c.coeff){delta+=f(A[j]-x,j)-f(A[j],j);A[j]-=x;}
   for(const [j,x] of d.coeff){delta+=f(A[j]+x,j)-f(A[j],j);A[j]+=x;}
   const temp=it<50000?0:(it%100000<65000?0.9:0.25);
   if(delta<=0||(temp>0&&rand()<Math.exp(-delta/temp))){score+=delta;select[i]=q;}else{for(const [j,x] of d.coeff)A[j]-=x;for(const [j,x] of c.coeff)A[j]+=x;}
   best=Math.min(best,score);
  }
  if(score===0)return {code:rows.map((r,i)=>r[select[i]].k).join(""),A,distance:D+low};
 }
 return {best};
}

function verify(n,code){
 const D=(n-2)*(n-3)/2,min=Math.floor(D/3),max=Math.ceil(D/3),choose4=n*(n-1)*(n-2)*(n-3)/24;
 const C2=Array.from({length:n},(_,i)=>i*(i-1)/2),C3=Array.from({length:n},(_,i)=>i*(i-1)*(i-2)/6),C4=Array.from({length:n},(_,i)=>i*(i-1)*(i-2)*(i-3)/24);
 const index=(a,b,c,d)=>a+C2[b]+C3[c]+C4[d];
 const seen=new Uint8Array(choose4), load=new Uint32Array(n*n);
 const partner=[[1,0,3,2],[2,3,0,1],[3,2,1,0]], T=[0,0,0,0];
 let k=0,visits=0;
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let d=c+1;d<n;d++){
  if(seen[index(a,b,c,d)])continue;
  const pm=partner[Number(code[k++])];if(!pm)throw Error("bad digit");
  for(let h=0;h<n;h++){
   T[0]=(a+h)%n;T[1]=(b+h)%n;T[2]=(c+h)%n;T[3]=(d+h)%n;
   let m=0;for(let j=1;j<4;j++)if(T[j]<T[m])m=j;
   const u=T[m],v=T[(m+1)%4],w=T[(m+2)%4],x=T[(m+3)%4];
   const q=index(u,v,w,x), r=((pm[m]-m+4)%4);
   if(seen[q]){if(seen[q]!==r)throw Error("bad stabilizer");continue;}
   seen[q]=r;visits++;
   for(let j=0;j<4;j++)if(j<pm[j]){const s=T[j],t=T[pm[j]];load[Math.min(s,t)*n+Math.max(s,t)]++;}
  }
 }
 if(k!==code.length||visits!==choose4)throw Error("bad cover");
 let a=Infinity,b=0,high=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const z=load[n*i+j];a=Math.min(a,z);b=Math.max(b,z);high+=+(z>min);}
 if(a!==min||b>max)throw Error("bad loads "+n);
 return {visits,distance:D+a,high,orbits:k};
}

const expected={"27":[400,650,981333813],"28":[433,735,214199261],"29":[468,819,1252805814],"30":[504,917,2804337278],"31":[541,1015,1486901904],"32":[580,1128,3252621272],"33":[620,1240,2923457332],"34":[661,1368,3687372377],"35":[704,1496,919769135],"36":[748,1641,3491597001],"37":[793,1785,3208699108],"38":[840,1947,2082271233],"39":[888,2109,1152188335],"40":[937,2290,3582689547],"41":[988,2470,3606635992],"42":[1040,2670,3038177900],"43":[1093,2870,148421930],"44":[1148,3091,1714182323],"45":[1204,3311,3230856282],"46":[1261,3553,1657441857],"47":[1320,3795,963657422],"48":[1380,4060,3175733663],"49":[1441,4324,2397886983],"50":[1504,4612,2823207842],"51":[1568,4900,2261342530],"52":[1633,5213,1422040054],"53":[1700,5525,3724686786],"54":[1768,5863,4063969402],"55":[1837,6201,2004328759],"56":[1908,6566,1027710473],"57":[1980,6930,3313095127],"58":[2053,7322,653014956],"59":[2128,7714,336091574],"60":[2204,8135,2958401622],"61":[2281,8555,2935111959],"62":[2360,9005,3912840484],"63":[2440,9455,1246469019],"64":[2521,9936,430672844],"65":[2604,10416,994842752],"66":[2688,10928,4067932911],"67":[2773,11440,1866468084],"68":[2860,11985,3983090817],"69":[2948,12529,3218103282],"70":[3037,13107,3224361184],"71":[3128,13685,3789891142],"72":[3220,14298,100971210],"73":[3313,14910,309742777],"74":[3408,15558,2336706562],"75":[3504,16206,2456996797],"76":[3601,16891,1160327860],"77":[3700,17575,1256173336],"78":[3800,18297,1289152894],"79":[3901,19019,3445627052],"80":[4004,19780,2135651124]};
let total=0;
for(let n=27;n<=80;n++){
 const s=solve(n);if(!s.code)throw Error("no generated certificate "+n);
 const v=verify(n,s.code), h=s.code.split("").reduce((prev,x)=>Math.imul(prev^x.charCodeAt(0),16777619)>>>0,2166136261);
 if(v.distance!==expected[n][0]||v.orbits!==expected[n][1]||h!==expected[n][2])throw Error("certificate fingerprint "+n);
 total+=v.visits;console.log(n,v.distance,v.orbits);
}
if(total!==25540866)throw Error("bad total");
```

The [Chan–Pak orbit archive](https://github.com/eliottcassidy2000/math/blob/a01f15c1d95b3c661cc06ec2eef4b43b8515b614/01-canon/theorems/THM-5094-cyclic-orbit-profile-cost-and-sharp-sevenfold-path-floor.md) points to the distinction between generic translations and short orbits. The [two-anchor quartet archive](https://github.com/eliottcassidy2000/math/blob/57db1fa0ecfad4ac2be489129123b888991b4537/research/weil-witt-two-anchor-cross-ratio-loss.md) distinguishes signed data from the aggregate quantity decoded from them. And the [near-optimal rounding result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7142b42003b666011d37acce35adf508b9bd4487/sources/split-witt-denominator-balance-all-sizes-one-deficit.md) identifies the one-unit gap that the finite witnesses close in this range only. No all-size theorem or global gluing follows.
