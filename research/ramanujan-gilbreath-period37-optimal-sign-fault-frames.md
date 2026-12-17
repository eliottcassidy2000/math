# The 37-clock needs three calibrated frames for one wrong sign

**FINITE-EXACT.** Read an unordered color bag of a signed quadrilateral in the auxiliary period-37 cover, with its four signs measured in each of several fixed named sheet gauges. The colors and frame labels are trusted; at most one sign bit across the entire bank is wrong. The sharp budget is **three whole frames**. If the frames must form a set invariant under Frobenius, the sharp budget is **six**. One optimal invariant set has Hamming distance 10, hence can even correct four wrong sign bits. A mislabeled vertex is a different fault and is not covered by the one-bit claim.

## What is measured

Use the [native 37-clock](https://github.com/eliottcassidy2000/math/blob/b2c9d5aa08d2b32ddc49b43bf29a32684c2317f6/research/gilbreath-37-clock-antipodal-color-switches-and-three-42-prisms.md) and the [calibrated bags and Frobenius action](https://github.com/eliottcassidy2000/math/blob/f8b687fee1c2a6eb9227db07d3303b773c71391e/research/heraclitus-period37-quadrilateral-sheet-gauge-location.md). A frame orders no edges: four distinct colors label the four coordinates within every ambiguous fiber, whereas singleton fibers already identify location. For the two candidates, corresponding signs differ in gauge g by the bit y + <m,g>, where m marks the symmetric difference of the two endpoint sets. This gives 486 rows of four affine forms. Their XOR is independent of g and equals the difference of cycle lift parities because each vertex occurs twice around each cycle. The [older rooted trace cut code](https://github.com/eliottcassidy2000/math/blob/4a4913a5531c24b8aa9029a97034142a98e39cfb/05-knowledge/results/kaczynski_rooted_fourth_trace_cut_code_20261212.md) uses componentwise cut syndromes for distance. Here the comparison is between different locations, so one must use the actual matched-color endpoints before taking a Hamming weight.

For the two perfect frames A=70844 and B=105457, same-lift candidates differ in at least two coordinates in each frame (parity is even and the frames are clean-injective), so four overall. Opposite-lift candidates differ in an odd number of coordinates in **every** frame. Thus A, B and any third frame attain distance at least three. The two perfect frames alone have distance two on exactly 90 pairs.

To exclude **arbitrary** pairs of frames it suffices to consider the 144 opposite-lift pairs. Each frame sees distance one or three on each, and a pair must see distance three in at least one frame for each pair of locations. First require this on the 72 pairs having a zero affine form (one identical signed edge). The largest coverage by one gauge is 52. Discard gauges covering fewer than 20 and pairs whose summed coverage is below 72. Exactly 4,716 unordered gauge pairs cover all 72, and every one misses at least one of the other 72 opposite-lift pairs. This rules out distance three without using the same-lift tests.

For invariant sets, normalization fixes g_18=0; the Frobenius permutation on these normalized gauges has one orbit of size 2, five of size 6, and 7,280 of size 18. The size-two orbit is A,B and fails; there is no smaller nonempty invariant set except that orbit. The six-frame orbit of 29726 has exact distance ten across all 486 fibers, proving sharpness at six. This requires the full labeled collection of frames as readout; taking the unordered bag of frames, or reducing everything to the cycle parity, is not the same operation.

This is a signed finite cover, not the consecutive-prime leading column. The [gap-hole criterion](https://github.com/eliottcassidy2000/math/blob/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a/research/gilbreath-leading-one-exact-gap-hole-criterion.md) there needs integer right-edge magnitudes. Just as holonomy loses location, binary reduction alone loses the dominating lower gate: drivers (2,1) have no hole, whereas (4,1) has one, despite the same parity vector. Appending half-gap 3 to (2,1) passes the immediate test but produces (3,1,0), whose own half-gap 1 fails. Closure of the no-hole condition under all passing appends is therefore false in the abstract driver model.

## Self-contained JavaScript replay

```js

const q=1<<18,z=[217303,134320];
function m(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&q)a^=262273}return c}
function M([a,b],[c,d]){let t=m(b,d);return [m(a,c)^m(t,2048),m(a,d)^m(b,c)^t]}
function P(a,n){let b=[1,0];while(n){if(n&1)b=M(b,a);a=M(a,a);n>>=1}return b}
const t=Array.from({length:37},(_,i)=>P(z,i)[1]),u=P([2,0],1533)[0],ix=new Map(Array.from({length:171},(_,i)=>[P([u,0],i)[0],i]));
const C=[];for(let i=1;i<=18;i++){C[i]=[];for(let j=i+1;j<=18;j++){const v=P([m(t[i],t[j]),0],q-2)[0];C[i][j]=[j-i,i+j].map(k=>ix.get(P([m(t[k],v),0],511)[0]));}}
const B=new Map();
for(let a=1;a<=18;a++)for(let b=a+1;b<=18;b++)for(let c=b+1;c<=18;c++)for(let d=c+1;d<=18;d++)for(let v of [[a,b,c,d],[a,b,d,c],[a,c,b,d]]){
const E=v.map((x,i)=>[x,v[(i+1)%4]].sort((a,b)=>a-b));
for(let j=0;j<16;j++){let row=E.map(([x,y],i)=>[C[x][y][j>>i&1],(1<<(x-1))|(1<<(y-1)),j>>i&1]).sort((a,b)=>a[0]-b[0]);
const key=row.map(x=>x[0]).join(","); if(!B.has(key))B.set(key,[]);B.get(key).push(row);
}}
const rows=[];for(const [key,F] of B)if(F.length>1){if(F.length!==2||new Set(F[0].map(x=>x[0])).size!==4)throw Error(key);rows.push(F[0].map(([_,m,y],j)=>[m^F[1][j][1],y^F[1][j][2]]));}
if(rows.length!==486||B.size!==146394)throw Error("fiber count");

const pc=new Uint8Array(1<<18);
for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]^(i&1);
function d(r,g){return (pc[r[0][0]&g]^r[0][1])+(pc[r[1][0]&g]^r[1][1])
                     +(pc[r[2][0]&g]^r[2][1])+(pc[r[3][0]&g]^r[3][1]);}
const odd=rows.filter(r=>r.reduce((s,[m,y])=>s^y,0));
const O=odd.filter(r=>r.some(([m,y])=>!m&&!y)), S=odd.filter(r=>!O.includes(r));
if(O.length!==72||S.length!==72)throw Error("odd rows");
const H=[],X=[],Y=[],Z=[];
for(let g=0;g<131072;g++){
  let c=0,x=0,y=0,z=0;
  for(let i=0;i<72;i++)if(d(O[i],g)===3){
    c++;if(i<32)x|=1<<i;else if(i<64)y|=1<<(i-32);else z|=1<<(i-64);
  }
  H[g]=c;X[g]=x;Y[g]=y;Z[g]=z;
}
if(H.reduce((a,b)=>Math.max(a,b),0)!==52)throw Error("single coverage");
const G=H.map((x,i)=>i).filter(i=>H[i]>=20).sort((a,b)=>H[b]-H[a]);
let partial=0,full=0;
for(let i=0;i<G.length;i++)for(let j=i;j<G.length;j++){
  const a=G[i],b=G[j];
  if(H[a]+H[b]<72)break;
  if((X[a]|X[b])!==-1||(Y[a]|Y[b])!==-1||(Z[a]|Z[b])!==255)continue;
  partial++;if(S.every(r=>d(r,a)+d(r,b)>=3))full++;
}
if(partial!==4716||full!==0)throw Error("two-frame exclusion");
const minDist=A=>Math.min(...rows.map(r=>A.reduce((s,g)=>s+d(r,g),0)));
if(minDist([70844,105457,0])!==3||
   rows.filter(r=>d(r,70844)+d(r,105457)===2).length!==90)throw Error("small banks");
function F(g){
  let h=0;for(let i=1;i<=18;i++){
    const j=2*i,k=Math.min(j,37-j);
    h|=((g>>(i-1)&1)^(j>18))<<(k-1);
  }
  return h&(1<<17)?h^((1<<18)-1):h;
}
const seen=new Uint8Array(1<<17),N={};
for(let g=0;g<1<<17;g++)if(!seen[g]){
  let n=0,h=g;do{seen[h]=1;n++;h=F(h);}while(h!==g);
  N[n]=(N[n]||0)+1;
}
if(JSON.stringify(N)!=='{"2":1,"6":5,"18":7280}')throw Error("orbit counts");
const orbit=[29726,70333,56307,70896,113489,105916];
if(!orbit.every((x,i)=>F(x)===orbit[(i+1)%6])||minDist(orbit)!==10)throw Error("orbit distance");
```
