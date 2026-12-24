# Two arc losses sometimes create a second integral H3 class

Take the two regular 5-tournaments 01234 and 56789, both advancing 1 or 2 mod 5, with every cross arc forward except 5→0 and 6→1. The earlier [single-arc audit](https://github.com/eliottcassidy2000/math/commit/792ebc00122f20e3cc8c2954607b6685a1c91033) found that all 45 single-arc deletion maps were integral H₃ isomorphisms. Here are all 990 simultaneous two-arc cards. No arcs are flipped.

| H₃ over ℤ | Number | Still strong | Image in the parent H₃=ℤ |
|---|---:|---:|---|
| 0 | 11 | 11 | zero |
| ℤ | 965 | 958 | integral isomorphism |
| ℤ² | 14 | 14 | split surjection, kernel ℤ |

Ten of the rank-two cards delete consecutive advance-1 arcs within one shore; the other four delete one of 1→2 or 4→0 and one of 6→7 or 9→5. The zero cards delete the following pairs (each two-digit word denotes one arc): 02+15, 02+17, 02+57, 06+15, 06+41, 06+57, 09+41, 15+96, 26+57, 41+96, 45+96. In particular, every disappearance and every rank gain occurs without loss of strong connectivity. These cards are **digraphs with two missing arcs**, not tournaments, so the rank gains do not refute a tournament-only bound.

For 954 cards a product of two directed-triangle cycles has parent coordinate ±1; this includes all rank-two cards. The other 25 surviving cards use mixed cycles, whose signed data are in the replay. All boundary matrices retain forbidden faces. Writing D_p for raw regular boundary with allowed p-path columns, rank H₃ equals |A₃|−rank D₃−rank D₄+rank(forbidden rows of D₄). The D₄ image is saturated by the displayed unit-pivot check, so its intersection with allowed cycles is saturated as well. The parent coordinate ±1 implies split surjectivity in every surviving case.

This contrasts with the [two-vertex deletion census](https://github.com/eliottcassidy2000/each-problem/commit/88403f743ce97f3ebf1eafbd101082dba1500331), where loss or preservation but no rank gain was seen in the perfect-return family. The rank-two cards are a specific reason not to extrapolate a one-arc stability theorem to a two-arc one.

## Exact replay

Runs the full 990-card census (may take several minutes). Expected counts: 11 zero, 940 product at rank one, 25 mixed at rank one, 14 product at rank two.

```js

const n=10;
function arc(i,j){if((i===da&&j===db)||(i===dc&&j===dd))return false;if(i===j)return false;if((i<5)===(j<5))return [1,2].includes((j-i+5)%5);return (i<5)!==([[0,5],[u,v+5]].some(([a,b])=>(i===a&&j===b)||(i===b&&j===a)));}
function paths(m,skip){let p=Array.from({length:n},(_,i)=>[i]).filter(a=>a[0]!==skip);for(let k=0;k<m;k++)p=p.flatMap(x=>Array.from({length:n},(_,i)=>i).filter(i=>i!==skip&&arc(x.at(-1),i)).map(i=>[...x,i]));return p}
function make(p){return p.map(x=>x.flatMap((_,i)=>{const z=x.filter((_,j)=>i!==j);return z.slice(1).some((v,k)=>v===z[k])?[]:[[z.join(""),i%2?-1n:1n,z.slice(1).every((v,k)=>arc(z[k],v))]]}));}
function eliminate(C,filter=false){const base=[],wait=[];let max=0n;function push(v){for(const [i,col] of base)if(v.has(i)){const a=v.get(i);for(const [j,c] of col){const z=(v.get(j)||0n)-a*c;if(z){v.set(j,z);if(z>max||-z>max)max=z>0n?z:-z;}else v.delete(j);}}
 if(v.size===0)return 0;const pivot=[...v].find(([i,c])=>c===1n||c===-1n);if(!pivot)return 2;const [i,c]=pivot;if(c===-1n)for(const [j,a] of v)v.set(j,-a);base.push([i,v]);return 1;}
for(const col of C){const v=new Map();for(const [i,a,good] of col){if(filter&&good)continue;v.set(i,(v.get(i)||0n)+a);}for(const [i,a] of v)if(!a)v.delete(i);if(push(v)===2)wait.push(v);}
for(let again=true;again;){again=false;for(let i=wait.length-1;i>=0;i--){let z=push(wait[i]);if(z!==2){wait.splice(i,1);if(z)again=true;}}}
return {rank:base.length,left:wait.length,max:String(max),reduce:V=>{const w=new Map(V);pushCheck: for(const [i,col] of base)if(w.has(i)){const a=w.get(i);for(const [j,c] of col){const z=(w.get(j)||0n)-a*c;if(z)w.set(j,z);else w.delete(j);}} return w;}};}


let u=1,v=1,da=-1,db=-1,dc=-1,dd=-1;
const Build=(skip)=>{const D3=make(paths(3,skip)),D4=make(paths(4,skip)),ker=eliminate(D3),Z=D3.length-ker.rank,B=eliminate(D4),bad=eliminate(D4,true);if(ker.left||B.left||bad.left)throw Error('nonunit');return {beta:Z-B.rank+bad.rank,B,bad,Z,n3:D3.length,n4:D4.length}};
const full=Build(-1), rows=[],arcs=[];for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(arc(i,j))arcs.push([i,j]);
const triangles=[];for(let i=0;i<5;i++)triangles.push([i,(i+1)%5,(i+3)%5]);
function wit(skip,A){for(const a of triangles)for(const c of triangles){const b=c.map(x=>x+5);if(a.includes(skip)||b.includes(skip))continue;
 const z=a.flatMap((x,k)=>b.map((y,l)=>[x,a[(k+1)%3],y,b[(l+1)%3]]));
 if(z.some(p=>p.slice(1).some((w,i)=>!arc(p[i],w))))continue;
 // Check all triangles' cross arcs for the chain condition, not only the concatenated paths.
 if(a.some(x=>b.some(y=>!arc(x,y))))continue;
 if([...A.reduce(z.map(p=>[p.join(""),1n])).values()].some(x=>x===1n||x===-1n))return [a,b];
}return null;}

const mixed = new Map([["0,2;4,1",[["3096",1],["0157",1],["0957",-1],["0967",1],["3079",1],["3067",1],["1367",1],["1396",1],["1379",1],["0179",1],["1967",-1],["1957",1],["0195",1]]],["0,2;4,5",[["3096",1],["0157",1],["0957",-1],["0967",1],["3079",1],["3067",1],["1367",1],["1396",1],["1379",1],["0179",1],["1967",-1],["1957",1],["0195",1]]],["0,2;4,7",[["3096",1],["0157",1],["0957",-1],["0967",1],["3079",1],["3067",1],["1367",1],["1396",1],["1379",1],["0179",1],["1967",-1],["1957",1],["0195",1]]],["0,6;1,7",[["4157",1],["3015",-1],["4127",-1],["3012",1],["3085",1],["1385",1],["0185",1],["0128",1],["3078",1],["1378",1],["1278",-1],["0278",1],["3412",-1],["3415",1],["4027",1],["3402",1],["1340",1],["1240",-1],["1230",1],["0123",1],["1345",-1],["1245",1],["0125",-1],["2457",1],["0257",1],["0157",-1],["2407",-1],["2307",1],["0237",-1],["0137",1]]],["0,6;4,5",[["4967",1],["2467",1],["4157",1],["3017",1],["3015",-1],["3085",1],["3078",1],["3415",1],["3417",-1],["3485",-1],["1348",-1],["1248",1],["1347",1],["1247",-1],["0127",1],["2496",1],["0296",1],["1378",1],["0178",1],["0128",-1],["0157",-1],["0967",-1],["0267",1],["0957",1],["4957",-1],["2495",-1],["2485",1],["0295",-1],["0285",1]]],["0,6;4,7",[["4157",1],["3017",1],["3015",-1],["3085",1],["1385",1],["0185",1],["3078",1],["1378",1],["0178",1],["3415",1],["3417",-1],["1345",-1],["1245",1],["0125",-1],["3407",1],["1340",1],["1240",-1],["1230",1],["0123",1],["2457",1],["2407",-1],["2307",1],["0257",1],["0157",-1],["0237",-1],["0137",1]]],["0,9;1,5",[["4196",1],["4126",-1],["3012",1],["0619",1],["3061",1],["3412",-1],["4026",1],["3402",1],["2406",-1],["2306",1],["1340",1],["1240",-1],["1230",1],["0123",1],["0236",-1],["0136",1],["1361",1],["1341",-1],["1261",-1],["1241",1],["2679",1],["2619",-1],["2419",1],["0679",-1],["2496",1],["0296",1],["0279",1],["0267",1],["0196",-1]]],["0,9;1,7",[["4156",1],["4126",-1],["3012",1],["0685",-1],["0615",1],["3061",1],["3412",-1],["4026",1],["3402",1],["1340",1],["1240",-1],["1230",1],["0123",1],["1361",1],["0268",1],["0285",1],["1341",-1],["1261",-1],["1241",1],["2406",-1],["2306",1],["0236",-1],["0136",1],["2456",1],["0256",1],["0156",-1],["2685",1],["2615",-1],["2415",1]]],["0,9;4,5",[["4196",1],["4126",-1],["3012",1],["0619",1],["3061",1],["3412",-1],["4026",1],["3402",1],["1340",1],["1240",-1],["1230",1],["0123",1],["1361",1],["0679",-1],["2496",1],["0296",1],["2406",-1],["2306",1],["0236",-1],["0136",1],["0279",1],["0196",-1],["0267",1],["1341",-1],["1261",-1],["1241",1],["2679",1],["2619",-1],["2419",1]]],["0,9;4,7",[["4156",1],["4126",-1],["3012",1],["0685",-1],["0615",1],["3061",1],["3412",-1],["4026",1],["3402",1],["1340",1],["1240",-1],["1230",1],["0123",1],["1361",1],["0268",1],["0285",1],["1341",-1],["1261",-1],["1241",1],["2406",-1],["2306",1],["0236",-1],["0136",1],["2456",1],["0256",1],["0156",-1],["2685",1],["2615",-1],["2415",1]]],["0,9;5,7",[["4156",1],["4126",-1],["3012",1],["0685",-1],["0615",1],["3061",1],["3412",-1],["4026",1],["3402",1],["1340",1],["1240",-1],["1230",1],["0123",1],["1361",1],["0268",1],["0285",1],["1341",-1],["1261",-1],["1241",1],["2406",-1],["2306",1],["0236",-1],["0136",1],["2456",1],["0256",1],["0156",-1],["2685",1],["2615",-1],["2415",1]]],["1,5;2,6",[["3096",1],["0257",1],["0957",-1],["0967",1],["0125",-1],["1257",-1],["0127",1],["3079",1],["3067",1],["1967",-1],["1367",1],["1957",1],["0195",1],["1396",1],["1379",1],["0179",1]]],["1,5;2,9",[["3096",1],["3079",1],["3067",1],["1367",1],["1267",-1],["0267",1],["1396",1],["0196",1],["0126",-1],["1379",1],["0179",1],["0127",1]]],["1,7;2,6",[["3096",1],["0967",1],["0957",-1],["0157",1],["0127",-1],["3079",1],["3067",1],["1367",1],["1396",1],["0129",1],["1379",1],["1279",-1],["0279",1],["1967",-1],["1957",1],["0195",1]]],["1,7;2,9",[["3096",1],["3079",1],["3067",1],["1367",1],["1267",-1],["0267",1],["1396",1],["0239",-1],["0139",1],["0196",1],["1239",1],["0123",1],["1379",1],["1279",-1],["0126",-1],["0279",1]]],["1,7;9,6",[["4156",1],["4126",-1],["3012",1],["0685",-1],["0615",1],["3061",1],["0268",1],["3412",-1],["4026",1],["3402",1],["1340",1],["1240",-1],["1230",1],["0123",1],["1361",1],["0285",1],["1341",-1],["1261",-1],["1241",1],["2406",-1],["2306",1],["0236",-1],["0136",1],["2456",1],["0256",1],["0156",-1],["2685",1],["2615",-1],["2415",1]]],["2,6;4,1",[["3096",1],["0957",-1],["0967",1],["0157",1],["3079",1],["3067",1],["1367",1],["1396",1],["1379",1],["0179",1],["1967",-1],["1957",1],["0195",1]]],["2,6;4,5",[["3096",1],["0957",-1],["0967",1],["0157",1],["3079",1],["3067",1],["1367",1],["1396",1],["1379",1],["0179",1],["1967",-1],["1957",1],["0195",1]]],["2,6;4,7",[["3096",1],["0957",-1],["0967",1],["0157",1],["3079",1],["3067",1],["1367",1],["1396",1],["1379",1],["0179",1],["1967",-1],["1957",1],["0195",1]]],["2,9;4,1",[["3096",1],["3079",1],["3067",1],["1367",1],["1267",-1],["0127",1],["0267",1],["1396",1],["0196",1],["1379",1],["0179",1],["0126",-1]]],["2,9;4,5",[["3096",1],["3079",1],["3067",1],["1367",1],["1267",-1],["0127",1],["0267",1],["1396",1],["0196",1],["1379",1],["0179",1],["0126",-1]]],["2,9;4,7",[["3096",1],["3079",1],["3067",1],["1367",1],["1267",-1],["0127",1],["0267",1],["1396",1],["0196",1],["1379",1],["0179",1],["0126",-1]]],["2,9;5,7",[["3096",1],["0126",-1],["3079",1],["3067",1],["1396",1],["0196",1],["1379",1],["0179",1],["0127",1],["1367",1],["1267",-1],["0267",1]]],["4,7;9,6",[["4156",1],["4126",-1],["3012",1],["0685",-1],["0615",1],["0268",1],["3061",1],["3412",-1],["4026",1],["3402",1],["1340",1],["1240",-1],["1230",1],["0123",1],["1361",1],["0285",1],["1341",-1],["1261",-1],["1241",1],["2406",-1],["2306",1],["0236",-1],["0136",1],["2456",1],["0256",1],["0156",-1],["2685",1],["2615",-1],["2415",1]]],["5,7;9,6",[["4156",1],["4126",-1],["3012",1],["0685",-1],["0615",1],["3061",1],["0268",1],["3412",-1],["4026",1],["3402",1],["1340",1],["1240",-1],["1230",1],["0123",1],["1361",1],["0285",1],["1341",-1],["1261",-1],["1241",1],["2406",-1],["2306",1],["0236",-1],["0136",1],["2456",1],["0256",1],["0156",-1],["2685",1],["2615",-1],["2415",1]]]]);
const census = {};
for(let a=0;a<45;a++)for(let b=a+1;b<45;b++){
  [da,db]=arcs[a];[dc,dd]=arcs[b]; const Q=Build(-1);
  const z=mixed.get(arcs[a].join(",")+";"+arcs[b].join(","));
  const key=Q.beta+"/"+(wit(-1,full.B)?"product":z?"mixed":"none");
  census[key]=(census[key]||0)+1;
  if(Q.beta>0&&key.endsWith("/none"))throw Error("missing primitive image");
  if(z){const c=new Map();for(let [w,k] of z){
    const p=[...w].map(Number);if(p.slice(1).some((v,i)=>!arc(p[i],v)))throw Error("bad path");
    for(let [j,l] of make([p])[0])c.set(j,(c.get(j)||0n)+BigInt(k)*l);
  }if([...c.values()].some(Boolean)||![...full.B.reduce(z.map(([w,k])=>[w,BigInt(k)])).values()].some(k=>k===1n||k===-1n))throw Error("bad certificate");}
}
console.log(census);

```
