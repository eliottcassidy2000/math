# Exact displacement radius for the nine-read two-error Collatz repair

**FINITE-EXACT.** Keep the fourteen named reads in the T=1373 minus square of side U=17917453517. Write N=vU=151146495560252621. Allow nine additional distinct physical products within a common integer radius R of some kN with 1≤k≤1927 (the multiple-of-four phase grid through 7708). For the twenty named tables, the exact least radius that makes these 23 reads correct two errors is

**R = floor(N/4)−206 = 37786623890062949.**

The earlier [ten-read narrow-window theorem](https://github.com/eliottcassidy2000/math/blob/10068fd0de7b01a3a1148c2c84acae75608eaa17/research/collatz-two-error-bank-ten-displaced-reads-sharp.md) restricts the radius to 2500. The [nine-read unrestricted bank](https://github.com/eliottcassidy2000/math/blob/2105faea1ba14316105cb9ce5071135eaccadd3e/research/heraclitus_collatz_nine_displaced_reads_sharp_physical_two_error_20261216.md) allows off-grid strips. This prices the exact radius at which nine becomes possible when measuring from the original grid.

## What forces the radius

Among the named pairs (i,i+10) for 0≤i<9, every original distance is three. Through the radius in the theorem, no single read distinguishes more than two of them. Nine reads must hit exactly two of these pairs apiece. There are 27 positive distance deficits among all 190 pairs; we track them all. Let W=floor(N/4)−220. Even allowing unlimited reuse of every useful read word up to W−1 leaves no nine-read repair. Through W+14, the only additional useful word on those 27 deficits occurs in one short run with endpoints X−14 and X, where X=287593994427270674828. Thus at least one product must come from this run, no matter what the other eight products are. The first fourteen candidates in descending order have no factor pair in the square. Recursive Lucas certificates check every prime factor; exact divisor enumeration supplies the obstruction. The next product X−14 factors as 16845785682×17072162727. Eight more products within the same radius give all 190 distances at least five.

### Replay

Run with Node. The quota is proved across the retained windows, not only at the centers. The search branches on each possible word serving an outstanding tight pair; overserving such a pair would leave another tight pair unfulfilled. Ignoring word reuse in this lower-bound search only makes the test easier.

```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n],v=6144n*1373n+1n,U=2124n*v-895n,N=v*U;
const mod=(x,p)=>(x%p+p)%p;
const m=a.map(x=>(x*N-mod(x*1229n-4n*1227n,6144n))/4n);m.push(...m.map(x=>x+12n));
const twin=p=>a.reduce((M,_,i)=>M|(Number(((p/m[i])^(p/m[i+10]))&1n)<<i),0);
const B=[3612,4032,5704,6016,6136,6192,7176,7224,7316,7316,7488,7544,7708,7708].map((y,i)=>BigInt(y/4)*N+BigInt([0,0,0,-376,0,-387,0,0,0,-165,0,0,0,25][i]));
const D=[];for(let i=0;i<20;i++)for(let j=0;j<i;j++){const n=5-B.reduce((d,p)=>d+Number((p/m[i]^p/m[j])&1n),0);if(n>0)D.push([i,j,n]);}
const max=(x,y)=>x>y?x:y, min=(x,y)=>x<y?x:y;
const abs=x=>x<0n?-x:x;
const init=D.map(x=>x[2]), first=D.map(([i,j])=>i===j+10&&j<9);
for(let j=0;j<9;j++)if(!D.some(([i,k,n])=>i===j+10&&k===j&&n===2))throw Error('twin baseline');
function menus(w){
 const out=[];
 for(let lo=1n;lo<=1927n*N+w;){
  const hi=m.reduce((r,d)=>min(r,(lo/d+1n)*d-1n),1927n*N+w);
  for(let k=max(1n,(lo-w+N-1n)/N);k<=1927n&&k*N-w<=hi;k++){
   const x=max(lo,k*N-w),y=min(hi,k*N+w);if(x>y)continue;
   const d=D.map(([i,j])=>Number((x/m[i]^x/m[j])&1n)), c=d.reduce((s,v,i)=>s+(first[i]?v:0),0);
   if(c>2)throw Error('tight quota'); if(c===2)out.push({x,y,d});
  }
  lo=hi+1n;
 }
 return out;
}
function feasible(A){
 const bad=new Set();
 function rec(r,n){
  if(!n)return r.every(x=>x===0);
  if(r.some(x=>x>n))return false;
  const key=r.join('')+':'+n;if(bad.has(key))return false;
  let L=null;
  for(let j=0;j<r.length;j++)if(first[j]&&r[j]){
    const S=A.filter(o=>o.d[j]);if(!L||S.length<L.length)L=S;
  }
  if(!L)return false;
  for(const o of L)if(!o.d.some((x,i)=>x&&first[i]&&!r[i])){
    if(rec(r.map((x,i)=>Math.max(0,x-o.d[i])),n-1))return true;
  }
  bad.add(key);return false;
 }
 return rec(init,9);
}
const W=N/4n-220n, X=287593994427270674828n;
const L=menus(W-1n), H=menus(W+14n), codes=new Set(L.map(o=>o.d.join('')));
const extra=H.filter(o=>!codes.has(o.d.join('')));
if(feasible(L)||extra.length!==1||extra[0].x!==X-14n||extra[0].y!==X)throw Error('new word');
const rows=[[["2",2],["71898498606817668707",1]],[["997",1],["66089",1],["94513",1],["46181063",1]],[["2",1],["3",1],["19",1],["220373",1],["11447656187833",1]],[["5",2],["11",1],["23",1],["37",1],["154279",1],["7965457847",1]],[["2",3],["187723559",1],["191501000167",1]],[["3",2],["487",1],["1213",1],["54093806266637",1]],[["2",1],["7",2],["11279",1],["260185530294941",1]],[["73",1],["5861",1],["14741",1],["176053",1],["259009",1]],[["2",2],["3",1],["5",1],["17",2],["88389991",1],["187640953",1]],[["13",1],["29",1],["762848791584272347",1]],[["2",1],["53",1],["54601",1],["49690498174453",1]],[["3",1],["41",1],["4441",1],["526494608493419",1]],[["2",7],["23688727",1],["94847987461",1]],[["5",1],["7",1],["6781",1],["57326299",1],["21138011",1]],[["2",1],["3",2],["11",1],["255239177",1],["5690720909",1]]];
const proofs={"3":[2,[["2",1]]],"5":[2,[["2",2]]],"7":[3,[["2",1],["3",1]]],"11":[2,[["2",1],["5",1]]],"13":[2,[["2",2],["3",1]]],"17":[3,[["2",4]]],"19":[2,[["2",1],["3",2]]],"23":[5,[["2",1],["11",1]]],"29":[2,[["2",2],["7",1]]],"31":[3,[["2",1],["3",1],["5",1]]],"37":[2,[["2",2],["3",2]]],"41":[6,[["2",3],["5",1]]],"43":[3,[["2",1],["3",1],["7",1]]],"47":[5,[["2",1],["23",1]]],"53":[2,[["2",2],["13",1]]],"59":[2,[["2",1],["29",1]]],"61":[2,[["2",2],["3",1],["5",1]]],"67":[2,[["2",1],["3",1],["11",1]]],"71":[7,[["2",1],["5",1],["7",1]]],"73":[5,[["2",3],["3",2]]],"79":[3,[["2",1],["3",1],["13",1]]],"83":[2,[["2",1],["41",1]]],"89":[3,[["2",3],["11",1]]],"101":[2,[["2",2],["5",2]]],"103":[5,[["2",1],["3",1],["17",1]]],"113":[3,[["2",4],["7",1]]],"131":[2,[["2",1],["5",1],["13",1]]],"139":[2,[["2",1],["3",1],["23",1]]],"149":[2,[["2",2],["37",1]]],"173":[2,[["2",2],["43",1]]],"179":[2,[["2",1],["89",1]]],"193":[5,[["2",6],["3",1]]],"223":[3,[["2",1],["3",1],["37",1]]],"263":[5,[["2",1],["131",1]]],"271":[6,[["2",1],["3",3],["5",1]]],"293":[2,[["2",2],["73",1]]],"409":[21,[["2",3],["3",1],["17",1]]],"431":[7,[["2",1],["5",1],["43",1]]],"463":[3,[["2",1],["3",1],["7",1],["11",1]]],"487":[3,[["2",1],["3",5]]],"557":[2,[["2",2],["139",1]]],"751":[3,[["2",1],["3",1],["5",3]]],"773":[2,[["2",2],["193",1]]],"863":[5,[["2",1],["431",1]]],"997":[7,[["2",2],["3",1],["83",1]]],"1021":[10,[["2",2],["3",1],["5",1],["17",1]]],"1039":[3,[["2",1],["3",1],["173",1]]],"1213":[2,[["2",2],["3",1],["101",1]]],"1409":[3,[["2",7],["11",1]]],"1489":[14,[["2",4],["3",1],["31",1]]],"1579":[3,[["2",1],["3",1],["263",1]]],"2437":[2,[["2",2],["3",1],["7",1],["29",1]]],"2549":[2,[["2",2],["7",2],["13",1]]],"2819":[2,[["2",1],["1409",1]]],"2857":[11,[["2",3],["3",1],["7",1],["17",1]]],"3457":[7,[["2",7],["3",3]]],"3637":[2,[["2",2],["3",2],["101",1]]],"3907":[2,[["2",1],["3",2],["7",1],["31",1]]],"4441":[21,[["2",3],["3",1],["5",1],["37",1]]],"4451":[2,[["2",1],["5",2],["89",1]]],"4457":[3,[["2",3],["557",1]]],"4931":[6,[["2",1],["5",1],["17",1],["29",1]]],"5639":[7,[["2",1],["2819",1]]],"5861":[3,[["2",2],["5",1],["293",1]]],"6781":[2,[["2",2],["3",1],["5",1],["113",1]]],"11279":[7,[["2",1],["5639",1]]],"14741":[2,[["2",2],["5",1],["11",1],["67",1]]],"15497":[3,[["2",3],["13",1],["149",1]]],"23003":[2,[["2",1],["7",1],["31",1],["53",1]]],"27917":[2,[["2",2],["7",1],["997",1]]],"50387":[2,[["2",1],["7",1],["59",1],["61",1]]],"54601":[22,[["2",3],["3",1],["5",2],["7",1],["13",1]]],"58193":[3,[["2",4],["3637",1]]],"63073":[5,[["2",5],["3",3],["73",1]]],"66089":[3,[["2",3],["11",1],["751",1]]],"92761":[26,[["2",3],["3",1],["5",1],["773",1]]],"93281":[3,[["2",5],["5",1],["11",1],["53",1]]],"94513":[5,[["2",4],["3",1],["11",1],["179",1]]],"107101":[6,[["2",2],["3",2],["5",2],["7",1],["17",1]]],"154279":[3,[["2",1],["3",3],["2857",1]]],"176053":[2,[["2",2],["3",1],["17",1],["863",1]]],"203921":[3,[["2",4],["5",1],["2549",1]]],"206191":[12,[["2",1],["3",2],["5",1],["29",1],["79",1]]],"220373":[2,[["2",2],["37",1],["1489",1]]],"249257":[3,[["2",3],["7",1],["4451",1]]],"252293":[2,[["2",2],["63073",1]]],"259009":[17,[["2",6],["3",1],["19",1],["71",1]]],"407843":[2,[["2",1],["203921",1]]],"470153":[5,[["2",3],["17",1],["3457",1]]],"502507":[2,[["2",1],["3",2],["27917",1]]],"1150151":[7,[["2",1],["5",2],["23003",1]]],"2113801":[19,[["2",3],["3",1],["5",2],["13",1],["271",1]]],"3299057":[3,[["2",4],["206191",1]]],"3948121":[23,[["2",3],["3",2],["5",1],["11",1],["997",1]]],"4099187":[6,[["2",1],["7",1],["13",1],["101",1],["223",1]]],"4894117":[5,[["2",2],["3",1],["407843",1]]],"8532889":[22,[["2",3],["3",1],["7",1],["13",1],["3907",1]]],"21138011":[6,[["2",1],["5",1],["2113801",1]]],"23090531":[6,[["2",1],["5",1],["149",1],["15497",1]]],"23688727":[3,[["2",1],["3",1],["3948121",1]]],"31904897":[3,[["2",7],["249257",1]]],"46181063":[5,[["2",1],["23090531",1]]],"57326299":[2,[["2",1],["3",1],["103",1],["92761",1]]],"88389991":[3,[["2",1],["3",2],["5",1],["13",1],["31",1],["2437",1]]],"155191961":[3,[["2",3],["5",1],["7",1],["11",1],["50387",1]]],"187640953":[5,[["2",3],["3",1],["73",1],["107101",1]]],"187723559":[7,[["2",1],["11",1],["8532889",1]]],"198241201":[13,[["2",4],["3",2],["5",2],["53",1],["1039",1]]],"255239177":[3,[["2",3],["31904897",1]]],"630398081":[3,[["2",7],["5",1],["13",1],["17",1],["4457",1]]],"863200909":[6,[["2",2],["3",3],["17",1],["470153",1]]],"1065039827":[2,[["2",1],["463",1],["1150151",1]]],"1991364461":[2,[["2",2],["5",1],["29",1],["59",1],["58193",1]]],"3982728923":[2,[["2",1],["1991364461",1]]],"191501000167":[6,[["2",1],["3",1],["7",1],["23",1],["198241201",1]]],"71898498606817668707":[2,[["2",1],["187723559",1],["191501000167",1]]],"52998408277":[2,[["2",2],["3",1],["11",1],["17",1],["47",1],["502507",1]]],"11447656187833":[5,[["2",3],["3",3],["52998408277",1]]],"7965457847":[5,[["2",1],["3982728923",1]]],"54093806266637":[2,[["2",2],["4099187",1],["3299057",1]]],"260185530294941":[3,[["2",2],["5",1],["17",1],["4931",1],["155191961",1]]],"762848791584272347":[3,[["2",1],["3",1],["1579",1],["93281",1],["863200909",1]]],"8520318617":[3,[["2",3],["1065039827",1]]],"460097205319":[3,[["2",1],["3",3],["8520318617",1]]],"49690498174453":[2,[["2",2],["3",3],["460097205319",1]]],"526494608493419":[2,[["2",1],["409",1],["1021",1],["630398081",1]]],"94847987461":[7,[["2",2],["3",1],["5",1],["17",1],["19",1],["4894117",1]]],"5690720909":[2,[["2",2],["5639",1],["252293",1]]]};
const gcd=(a,b)=>b?gcd(b,a%b):a;
function pow(a,b,p){let x=1n;for(;b;b>>=1n,a=a*a%p)if(b&1n)x=x*a%p;return x;}
const verified=new Set([2n]);
function prime(p){
 if(verified.has(p))return;
 const row=proofs[String(p)];if(!row)throw Error('certificate missing');
 const [A,S]=row, a=BigInt(A);let n=1n;
 for(const [q,e] of S){const z=BigInt(q);prime(z);n*=z**BigInt(e);}
 if(n!==p-1n||pow(a,n,p)!==1n||S.some(([q])=>gcd(pow(a,n/BigInt(q),p)+p-1n,p)!==1n))throw Error('Lucas');
 verified.add(p);
}
for(let h=0;h<rows.length;h++){
 let divs=[1n],value=1n;
 for(const [q,e] of rows[h]){const p=BigInt(q);prime(p);value*=p**BigInt(e);
  divs=divs.flatMap(z=>Array.from({length:e+1},(_,i)=>z*p**BigInt(i)));}
 if(value!==X-BigInt(h))throw Error('factorization');
 if(divs.some(d=>d<=U&&value/d<=U)!==(h===14))throw Error('physical threshold');
}
const fac=[["9517371620","14340648967"],["16845785682","17072162727"],["16066036359","17206916143"],["9419463682","15837588652"],["12798367947","17206916143"],["16516891523","17258834099"],["16104334379","17700966952"],["15828294610","17875977587"],["15990524216","17694619380"]];
const add=fac.map(([a,b])=>{a=BigInt(a);b=BigInt(b);const q=a*b;
 if(a<1n||a>U||b<1n||b>U)throw Error('square');
 let k=(q+N/2n)/N;if(k<1n||k>1927n||abs(q-k*N)>W+14n)throw Error('window');
 return q;
});
if(!add.includes(X-14n)||new Set([...B,...add]).size!==23)throw Error('support');
for(let i=0;i<20;i++)for(let j=0;j<i;j++)if([...B,...add].reduce((s,q)=>s+Number((q/m[i]^q/m[j])&1n),0)<5)throw Error('distance');

```

This exact finite design result does not bear on integer Collatz descent.
