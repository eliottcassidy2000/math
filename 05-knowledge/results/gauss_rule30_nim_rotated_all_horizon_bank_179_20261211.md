# A 179-row bank works at every repairable Rule 30–Nim horizon

**Proved for cyclic width eight, with the same initial rows at all times.** This sharpens [Euler's 186-row upper bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796975523250109). Keep his nine rotated five-weight classes and replace the 141 unrotated rows by 134. All 52 positive repairable horizon representatives are still covered. Each of the 179 rows is individually necessary **within this bank**. With these particular 45 rotations fixed, every choice of unrotated supplement requires at least 104 rows, so this restricted optimum is between 149 and 179 total. No claim about the unrestricted optimum or the infinite CA.

Let \(g=18\) in the width-eight Nim field, a generator of the 255 nonzero weights. The unrotated part contains weight \(g^j\) iff bit \(j\) of the integer below is set (bits index **exponents**, not weight labels):

```text
4c94bdef6c2de510fbb0fd8d2c2606568fa165a6c04b9fd4add4c9437ef2d2b3
```

The rotated classes \((r,s)\) are \((5,15),(5,12),(7,32),(7,36),(5,9),(7,39),(5,49),(5,45),(7,28)\). At each class use five weights with exponents \(j\equiv-s\pmod {51}\). Rotation is applied to the new row before multiplying by its weight, as in [Shannon's rotation classification](rule30_nim_width8_relative_rotations_all_horizons_20261211.md).

## Exact test and the lower bound

Let \(Z_{h,r}(a)\) be the set of weight exponents killing the normalized Walsh mode \((a,1)\) at horizon \(h\) and phase \(r\). The true modes have \((a,1)\) multiplied in the dual field by \(g^u\), and their killers' exponents shift by \(-u\). Thus at fixed \(h,a\) one bit mask combines the five translated sets of each installed rotated class. For each scale not killed, record \(Z_{h,0}(a)-u\) as an unrotated obligation. The unrotated old-only axis is always uniform, so these are all remaining constraints. Their bit-mask replay gives exactly 124,805 obligations, 123,255 distinct. The stated 134 rows hit all of them. Each selected exponent is the unique hit of at least one obligation.

To certify the lower bound with these rotations fixed, first force 40 singleton exponents. After ignoring all obligations hit by those forced choices, greedily take disjoint obligations in increasing cardinality. The replay gives 56 disjoint pairs and eight disjoint quadruples, avoiding the singletons. Each forces one more row, proving the 104 lower bound regardless of how the remaining rows are selected. This packing argument uses no assumption that the greedy packing is optimal.

Finally the full unrotated bank has no effect on any of the four diagonal residual orbits at horizons 7, 19, 46, 49. Among the 45 rotated rows there are exactly 395 diagonal modes with just one rotated killer; each rotated row is uniquely responsible for at least one. Thus no single row of either kind can be dropped. Horizons 6, 13, 14 are excluded by the intrinsic biased-marginal obstruction, and all other positive times repeat using the existing preperiod-16 period-40 certificate.

## Replay

Integer Walsh sums for the normalized masks, then exact 255-bit shifts. No floating arithmetic or randomized certificate.

```js
const N=256,p=new Uint8Array(N);for(let i=1;i<N;i++)p[i]=p[i>>1]^(i&1);
function m(a,b,n=8){if(n===1)return a&b;const h=n>>1,L=(1<<h)-1,A=a&L,B=a>>h,C=b&L,D=b>>h,bd=m(B,D,h);return (m(A,C,h)^m(1<<(h-1),bd,h))|((m(A,D,h)^m(B,C,h)^bd)<<h)}
const T=Array.from({length:N},(_,w)=>Uint8Array.from({length:N},(_,a)=>{let z=0;for(let i=0;i<8;i++)z|=p[m(w,1<<i)&a]<<i;return z;}));

const E=[1];for(let i=1;i<255;i++)E.push(m(E[i-1],18));
const rr=(x,r)=>((x>>r)|(x<<(8-r)))&255,R=x=>rr(x,7)^(x|rr(x,1));
const B=[[5,15],[5,12],[7,32],[7,36],[5,9],[7,39],[5,49],[5,45],[7,28]];
const M=(1n<<255n)-1n;
function rot(x,s){const b=BigInt(s);return ((x<<b)|(x>>(255n-b)))&M}
const bit=Array.from({length:255},(_,i)=>1n<<BigInt(i));
let f=Array.from({length:256},(_,i)=>i), C=[],D=[];
for(let h=1;h<56;h++){
 f=f.map(R);if([6,13,14].includes(h))continue;
 const W=Array.from({length:256},(_,b)=>{const a=Int16Array.from(f,x=>p[x&b]?-1:1);for(let bit=1;bit<256;bit<<=1)for(let j=0;j<256;j+=2*bit)for(let l=j;l<j+bit;l++){const u=a[l],v=a[l+bit];a[l]=u+v;a[l+bit]=u-v;}return a;});
 let count=0, unique=0, lo=255, hist={};
 for(let a=0;a<256;a++){
  const z=[0n,0n,0n];let nz=0;
  for(let j=0;j<255;j++){
   const L=T[E[j]], b=L[1], u=L[a];
   if(!W[b][u]){z[0]|=bit[j];nz++;}
   if(!W[rr(b,5)][u])z[1]|=bit[j];
   if(!W[rr(b,7)][u])z[2]|=bit[j];
  }
  let kill=0n;
  // Each installed field weight has exponent -s, and the old mask's scale has exponent n.
  for(const [r,s] of B)for(let i=0;i<5;i++)kill|=rot(z[r===5?1:2],s+51*i);
  const miss=M^kill;
  if(miss){
   if(!nz)throw Error("supplement did not repair " + h);
   for(let j=0;j<255;j++)if(miss&bit[j]){C.push(rot(z[0],(255-j)%255));count++;if(nz===1)unique++;lo=Math.min(lo,nz);}
  }
 }
 D.push([h,count,unique,lo]);
}

const V=BigInt("0x4c94bdef6c2de510fbb0fd8d2c2606568fa165a6c04b9fd4add4c9437ef2d2b3");
const pc=v=>{let n=0;while(v){v&=v-1n;n++;}return n;};
const unique=new Map(), masks=[...new Set(C)];
let must=0n;
for(const v of masks){const w=v&V;if(!w)throw Error("uncovered");if(!(w&(w-1n)))unique.set(w,(unique.get(w)||0)+1);if(!(v&(v-1n)))must|=v;}
let shell=0n,packs=[];
const sparse=masks.filter(q=>!(q&must)).map(q=>[pc(q),q]).sort((a,b)=>a[0]-b[0]);
for(const [k,q] of sparse)if(!(q&shell)){shell|=q;packs.push(k);}
const out={rows:pc(V),mandatory:pc(must),minimal:unique.size,postRotation:C.length,distinct:masks.length,pack:packs.length,packSizes:packs.join(",")};
if(out.rows!==134||out.mandatory!==40||out.minimal!==134||out.postRotation!==124805||out.distinct!==123255)throw Error(JSON.stringify(out));
if(out.pack!==64)throw Error("packing");
const repaired=[7,19,46,49], diag=[];
for(const [r,s] of B)for(let i=0;i<5;i++)diag.push([r,(255-s-51*i)%255]);
const hits=diag.map(()=>[]);
f=Array.from({length:256},(_,i)=>i);
for(let h=1;h<=49;h++){
 f=f.map(R);const z=repaired.indexOf(h);if(z<0)continue;
 for(let k=0;k<diag.length;k++){
  const [r,j]=diag[k];
  for(let u=0;u<255;u++){
   const a=T[E[(j+u)%255]][1], b=rr(a,r);
   let c=0;for(let X=0;X<256;X++)c+=p[(a&X)^(b&f[X])]? -1:1;
   if(!c)hits[k].push(z*255+u);
  }
 }
}
const freq=new Uint8Array(1020);
for(const h of hits)for(const i of h)freq[i]++;
if(hits.some(h=>!h.some(i=>freq[i]===1))||freq.filter(x=>x===1).length!==395)throw Error("rotated witnesses");
console.log({...out,rotated:45,total:179,privateDiagonal:395});

```
