# No 60-gap depth-six affine run through 4×10^18

The prior [67-gap exclusion](https://github.com/eliottcassidy2000/math/blob/7ec42f2b22c2de4efeda8c27605ce0eee9efefdf/research/gilbreath-affine-cap1476-no-67-gaps-through-4e18.md) and [63-gap exclusion](https://github.com/eliottcassidy2000/abstract-structures/blob/680b0420fc08ef1834f032ef431a496f2789d10e/abstract-concepts/gilbreath-affine-cap1476-no-69-gaps-through-4e18.md) extend to length 60. Thus **at most 59 consecutive gaps** can belong to this marked depth-six affine family with all prime sites at most 4×10^18. We use the [published exhaustive prime-gap data](https://sweet.ua.pt/tos/gaps.html) for the cap 1476. The bound is not known to be attained and does not concern arbitrary Gilbreath rows.

The family is gap(j)=u+(v−u)b_(j mod 8)+a floor(j/8), with even u<v, nonzero even a, and both parity quartets having XOR one. For starts above 257, the [mod 3 and 5 calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/81cfcc548fd33ff07e62fdf9d8a204ba8930938e/abstract-concepts/gilbreath-depth-six-affine-drift-gap100-wheel.md) forces 30|a. A 60-gap word has four positions in block seven; the same phase in block zero differs by 7a. Hence 7|a|≤1474 and ±210 are both included. The two heights are capped separately using the last occurrence of each one.

## Exact census

There are 76 locally admissible shapes. The total number of CRT seed classes through 47 is 99,647,546, counted with their tapes and with height clipping. Of the 76 shapes, 75 lose all starts by prime 241. The last shape (a,u,v,b)=(-90,1308,1362,232) has a single live start after prime 257:
```
A = 1384232184447536653.
```
It is the *same* last start as in the 63-gap calculation, but the shorter-limit calculation is an independent exhaustive start sieve. The 23rd and 47th cumulative offsets are 28698 and 52368, both retained in the 60-gap prefix, and 263 divides both A+28698 and A+52368. Thus the one surviving start is also impossible.

For actual starts at most 257, direct prime enumeration to 1000 gives a maximum 60-gap span of 378 (199 to 577). The first seven complete blocks of a positive affine tape of nonzero even drift span at least 8(2+4+⋯+14)=448, excluding those starts as well.

## Replay

The speed-up over a full BigInt candidate loop is to hold starts as A=r+Mk, where M is the product through 41. The residues r are computed exactly as integers within the safe-number range. Use 43 and 47 to choose a table of allowed k mod 2021, indexed by r mod 43 and r mod 47. All higher prime tests evaluate (r mod p)+(M mod p)k, without constructing A as a floating point number. BigInt handles the height boundary and the final surviving starts.

```js
function shapes(N){
const W=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79].filter(p=>p<=N+1), A=[];
function offsets(a,u,v,b,L){let S=[0];for(let j=0;j<L;j++)S.push(S[j]+((b>>(j&7))&1?v:u)+a*(j>>3));return S;}
function survives(S,p,L){let lo=0,hi=0,n=0;for(let i=0;i<L;i++){const t=(S[i]%p+p)%p;if(t<32){const bit=1<<t;if(!(lo&bit)){lo|=bit;if(++n===p)return false;}}else if(t<64){const bit=1<<(t-32);if(!(hi&bit)){hi|=bit;if(++n===p)return false;}}else {return new Set(S.slice(0,L).map(v=>(v%p+p)%p)).size<p;}}return true;}
for(let a=-210;a<=210;a+=30)if(a)for(let b=0;b<256;b++){
const f=i=>(b>>(i&7))&1;if([0,1].some(i=>(f(i)^f(i+2)^f(i+4)^f(i+6))!==1))continue;
const J=[0,0];for(let i=0;i<N;i++)J[f(i)]=i>>3;
const low=J.map(j=>2-Math.min(0,a*j)), high=J.map(j=>1476-Math.max(0,a*j));if(low.some((x,i)=>x>high[i]))continue;
const R=[3,5,7].map(p=>{let T=new Uint8Array(p*p);for(let u=0;u<p;u++)for(let v=0;v<p;v++)T[u*p+v]=survives(offsets(a,u,v,b,8*p-1),p,8*p);return T;});
for(let ru=0;ru<210;ru+=2)for(let rv=0;rv<210;rv+=2){
if([3,5,7].some((p,i)=>!R[i][(ru%p)*p+rv%p]))continue;
for(let u=low[0]+(ru-low[0]%210+210)%210;u<=high[0];u+=210)for(let v=low[1]+(rv-low[1]%210+210)%210;v<=high[1];v+=210)if(v>u){
const S=offsets(a,u,v,b,N);if(W.every(p=>survives(S,p,S.length)))A.push([a,u,v,b,S]);
}
}
}return A;}
function liftFast(S){
const maxX=4000000000000000000n-BigInt(S.at(-1)),ps=[];
for(let p=2;p<=257;p++)if(!ps.some(d=>p%d===0))ps.push(p);
const good=ps.map(p=>{let ok=new Uint8Array(p).fill(1);for(const v of S)ok[(p-v%p)%p]=0;return ok;});
let R=[0],M=1, n0=0;
function inv(g,p){for(let i=1;i<p;i++)if(i*g%p===1)return i;throw Error("inv");}
for(;ps[n0]<=41;n0++){const p=ps[n0],I=inv(M%p,p),T=[],goodZ=[];good[n0].forEach((z,i)=>{if(z)goodZ.push(i)});for(const r of R){const w=r%p;for(const z of goodZ)T.push(r+M*((z-w+p)*I%p));}R=T;M*=p;}
if(ps[n0]!==43||ps[n0+1]!==47)throw Error("prime index");
const first=43,second=47,step=first*second,offsets=Array.from({length:step},()=>[]);
const o1=M%first,o2=M%second;
for(let r1=0;r1<first;r1++)for(let r2=0;r2<second;r2++){
const t=offsets[r1*second+r2];for(let j=0;j<step;j++)if(good[n0][(r1+o1*j)%first]&&good[n0+1][(r2+o2*j)%second])t.push(j);
}
n0+=2;const P=ps.slice(n0),Q=P.map(p=>M%p),B=good.slice(n0), MB=BigInt(M);
const count=new Array(P.length).fill(0),survivors=[];let seeds=0;
for(const r of R){const xlim=Math.floor((Number(maxX)-r)/M);const a=xlim<0?xlim:xlim+(BigInt(r)+BigInt(xlim+1)*MB<=maxX?1:BigInt(r)+BigInt(xlim)*MB>maxX?-1:0);
const rmod=P.map(p=>r%p);
for(const j of offsets[(r%first)*second+r%second]){
if(j>a)break;seeds++;
for(let k=j;k<=a;k+=step){
 if(r+M*k<=257)continue;let i=0;for(;i<P.length;i++){if(!B[i][(rmod[i]+Q[i]*k)%P[i]])break;count[i]++;}
 if(i===P.length)survivors.push(String(BigInt(r)+BigInt(k)*MB));
}
}}
const i=count.indexOf(0);return {seed:seeds,first:i<0?null:P[i],prev:i>=1?count[i-1]:null,survivors};
}
const tapes=shapes(60);
const rows=tapes.map(([a,u,v,b,S])=>({a,u,v,b,...liftFast(S)}));
if(rows.length!==76||rows.reduce((v,r)=>v+r.seed,0)!==99647546||
 Math.max(...rows.map(r=>r.first||0))!==241)throw Error("census");
const live=rows.filter(r=>r.survivors.length);
if(JSON.stringify(live)!==JSON.stringify([{a:-90,u:1308,v:1362,b:232,seed:887040,
 first:null,prev:null,survivors:["1384232184447536653"]}]))throw Error("final start");
const offsets=tapes.find(row=>row[0]===-90&&row[1]===1308&&row[2]===1362&&row[3]===232)[4];
const A=BigInt(live[0].survivors[0]);
for(const [i,s] of [[23,28698],[47,52368]])
 if(offsets[i]!==s||(A+BigInt(s))%263n)throw Error("veto");
const p=[];
for(let n=2;n<=1000;n++)if(!p.some(d=>n%d===0))p.push(n);
let span=0;for(let i=0;p[i]<=257;i++){
 if(!p[i+60])throw Error("short sieve");
 span=Math.max(span,p[i+60]-p[i]);
}
if(span!==378)throw Error("small start");
```
