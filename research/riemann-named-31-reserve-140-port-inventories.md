# The four port inventories at the 140-progression frontier

After the [physical exclusion of the 143 rung](https://github.com/eliottcassidy2000/math/blob/737f515c3659a9e96b14755b5df44952ffdcdf5c/research/heraclitus-named-steiner-143-excluded-by-eight-middle-clock-orbits.md), the next possible count is 140 progressions and 15 mixed triangles. Apply the same [pairwise signed-displacement test](https://github.com/eliottcassidy2000/math/blob/279c990591864e45d01ecf348f00130e8f86ee56/research/riemann-named-reserve-143-pair-displacement-filter.md). Six mod-33 profiles reduce to four. The saturated branch drops from 1,001 inventories to **56**, all of which already force one of each layer on the saturated clock.

| Port sizes | Deficiencies | Mod-33 | Pair displacement |
|---|---|---:|---:|
| (0,4,11) | (1,7,2) | 625 | 0 |
| (0,7,8) | (3,6,1) | 1,350 | 0 |
| (0,10,5) | (5,5,0) | 1,001 | 56 |
| (3,4,8) | (2,5,3) | 1,125 | 1,075 |
| (3,7,5) | (4,4,2) | 1,650 | 1,350 |
| (4,5,6) | (3,4,3) | 1,100 | 1,100 |

The entries are per orientation, with rotations understood. This is a filter on named signature counts, not physical placements. In the saturated branch both nonempty port sets must be even graphs; the five-set is the rainbow pentagon, and the ten-set consists only of Euler circuits. The other branches need a shared named boundary of positive size or separate signed closure of each port set if that boundary is empty. The replay uses the [fixed charge transfers](https://github.com/eliottcassidy2000/math/blob/37f3683add0dc7c055b017918ab16db25db71fda/research/cauchy-named-31-reserve-at-most-140-progressions.md) and cyclic sumsets on 31 residues. The [pairwise fill-energy reduction](https://github.com/eliottcassidy2000/math/blob/8e4d6236b0b8c9ed066d8f07993a4f252864b5ad/research/erdos-mersenne-binary-fill-exact-pairwise-energy.md) provides a distinct test after physical coordinates are assigned.

```js
const V=[0,1,2].flatMap(i=>[1,-2,4,-8,16].map(w=>{
 const c=[0,0,0],r=[0,0,0];c[i]=1;c[(i+2)%3]=2;r[i]=w;r[(i+2)%3]=[-10,5,20][i]*w;return [c,r];
}));
const J=[0,1,2].map(i=>V.filter(t=>t[0][i]===1).sort((a,b)=>[1,-2,4,-8,16].indexOf(a[1][i])-[1,-2,4,-8,16].indexOf(b[1][i])));
const mod=x=>(x%33+33)%33, opts=(i,k)=>{const R=[];function rec(j,k,v){if(j===4){R.push(v.concat(k));return;}for(let x=0;x<=k;x++)rec(j+1,k-x,v.concat(x));}rec(0,k,[]);return R;};
const shifts=[1,3,5].map(a=>Array.from({length:5},(_,j)=>a*2**j%31));
function sums(k,v){let S=1;for(let i=0;i<5;i++)for(let j=0;j<v[i];j++){const t=shifts[k][i];const rot=(x,t)=>((x<<t)|(x>>>(31-t)))&0x7fffffff;S=rot(S,t)|rot(S,31-t);}return S;}
function turn(S){let out=0;for(let i=0;i<31;i++)if(S>>i&1)out|=1<<((31-i)%31);return out;}
function rkey(v){return v.map(mod).join()}
function list(ks){
 const banks=ks.map((k,i)=>opts(i,k).map(v=>[v,v.reduce((s,n,k)=>s.map((x,c)=>x+n*J[i][k][1][c]),[0,0,0]),sums(i,v)]));
 const Map3=new Map;for(const c of banks[2]){const k=rkey(c[1]);if(!Map3.has(k))Map3.set(k,[]);Map3.get(k).push(c);}
 let tot=0,pass=0,A=[];
 for(const a of banks[0])for(const b of banks[1])for(const c of Map3.get(rkey(a[1].map((x,i)=>11-x-b[1][i])))??[]){
  tot++;const S=[a[2],b[2],c[2]];
  if(S.some((u,i)=>!(u&turn(S[(i+1)%3]))))continue;
  pass++;A.push([a[0],b[0],c[0]]);
 }
 return [tot,pass,A];
}

const expected=[
 [[0,4,11],[625,0]],[[0,7,8],[1350,0]],[[0,10,5],[1001,56]],
 [[3,4,8],[1125,1075]],[[3,7,5],[1650,1350]],[[4,5,6],[1100,1100]]
];
for(const [s,want] of expected){const z=list(s);if(z.slice(0,2).join()!==want.join())throw Error(s);
 if(s.join()==="0,10,5"&&z[2].some(v=>v[2].some(x=>x!==1)))throw Error("rainbow");
 console.log(s,z.slice(0,2));
}
```
