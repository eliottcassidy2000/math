# Four consecutive Rule 30–Nim reads can be jointly independent

**Exact finite result.** At cyclic width eight, use all 255 nonzero Nim weights on independent uniform initial rows and keep those same rows through three Rule 30 updates. The four weighted reads at times 0,1,2,3 are jointly uniform. This extends the three-read calculation discussed in the seminar. No row refresh, output rotation, or independent extra coins are needed. At width four, all 15 unrotated weights already fail for times 0,1,2. A deterministic three-row relative-phase supplement repairs width four, and three is optimal *after those 15 base rows*. There is no claim about the infinite single-seed trajectory.

## Fourier test with shared initial rows

Use the standard bit pairing and L_w for the transpose of Nim multiplication by w. For r time points h_j, the joint Walsh coefficient is a product over rows of

    2^(-n) sum_x (-1)^[sum_j (L_w a_j) dot R^(h_j)(x)].

A nonzero mode is killed exactly when one row has equally many signs of each type; the others need not be independent across time. With all nonzero weights, simultaneous scaling by L_v permutes factors. Normalize the last nonzero mask to 1, then test all earlier masks; a last-mask zero uses the shorter-time result. The original conventions are from the [unrotated horizon census](https://github.com/eliottcassidy2000/math/commit/89e31c5546acc016c7d5c5c62ccf63fcfae40f69).

The replay encodes each one-time character as eight 32-bit truth-table words. Composition of signs becomes XOR, and balanced means exact popcount 128. All 16,777,216 normalized four-time modes have a killing weight; the latest first killer in ascending numeric order is 139, only for (105,150,252,1). This last figure is for normalized modes, **not** a certificate that weights 1–139 work by themselves. All 65,536 normalized three-time modes and the two-time modes are also checked. The subgroup of 85 cubes does not suffice, nor does any translate of it. The full-support mode (53,1,45,1) survives all 85 cubes. Further, no unrotated bank of arbitrary weights can make times 0 through 6 jointly independent, since [the marginal at time 6](https://github.com/eliottcassidy2000/math/commit/e65beec3b929c4dd54594d2780e7b70aadc70b73) is intrinsically biased. The maximum number of initial consecutive unrotated reads at this width is therefore between four and six.

## Width four: exactly three repair rows after the unrotated base

At width four the entire surviving three-time spectrum is the 15 scalar multiples of (5,9,1). Install three additional rows. Entries below are (weight, added output phase at time 1, added output phase at time 2), using left spatial rotations before field multiplication:

    (1,0,1), (4,0,1), (10,2,3).

Their zero factors cover all 15 modes. Among all 15 weights and all 16 pairs of relative phases, one row kills at most seven of those 15 modes, so two rows cannot suffice. These are deterministic reads of the unchanged cyclic dynamics, not a modification to the row update.

## Integer replay (JavaScript)

```js

const n=8,N=256,M=255,p=new Uint8Array(N);
for(let i=1;i<N;i++)p[i]=p[i>>1]^(i&1);
function mul(a,b,n=8){
 if(n===1)return a&b;
 let h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
const T=Array.from({length:N},(_,w)=>Array.from({length:N},(_,a)=>{
 let mask=0;for(let i=0;i<n;i++)mask|=p[mul(w,1<<i)&a]<<i;return mask;
}));
const rr=(x,r)=>((x>>r)|(x<<(n-r)))&M;
const step=x=>rr(x,7)^(x|rr(x,1));

function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
const A=[];let f=Array.from({length:N},(_,x)=>x);
for(let h=0;h<=3;h++){
 let ar=new Uint32Array(N*8);
 for(let a=0;a<N;a++)for(let x=0;x<N;x++)ar[a*8+(x>>5)]|=p[a&f[x]]<<(x&31);
 A.push(ar);f=f.map(step);
}

function zero(w,z){
 const L=T[w], indices=z.map(a=>8*L[a]); let k=0;
 for(let s=0;s<8;s++){let x=0;for(let j=0;j<z.length;j++)x^=A[j][indices[j]+s];k+=pop(x);}
 return k===128;
}
for(let a=0;a<256;a++)if(!T.slice(1).some((_,i)=>zero(i+1,[a,1])))throw Error("pair");

{let max=0, total=0;
for(let b=0;b<256;b++)for(let a=0;a<256;a++){
 let w=1;
 for(;w<256;w++){
  const tr=T[w],i=tr[a]*8,j=tr[b]*8,l=tr[1]*8;
  let cnt=0;for(let k=0;k<8;k++)cnt+=pop(A[0][i+k]^A[1][j+k]^A[2][l+k]);
  if(cnt===128)break;
 }
 if(w===256)throw Error("three");if(w>max)max=w;total++;
}
if(total!==65536||max!==18)throw Error('triple');}
const full=(()=>{

const h=3,X0=A[0],X1=A[1],X2=A[2],X3=A[h];
let max=0, worst=[], failures=[], histogram=new Uint32Array(256);
for(let b=0;b<256;b++)for(let c=0;c<256;c++)for(let a=0;a<256;a++){
  let w=1;
  for(;w<256;w++){
    const tr=T[w],i=tr[a]*8,j=tr[b]*8,k=tr[c]*8,l=tr[1]*8;
    let cnt=0;
    for(let z=0;z<8;z++)cnt+=pop(X0[i+z]^X1[j+z]^X2[k+z]^X3[l+z]);
    if(cnt===128)break;
  }
  if(w>max){max=w;worst=[];}
  if(w===max)worst.push([a,b,c,1]);
  if(w===256){failures.push([a,b,c,1]);if(failures.length>=8)return {max,failures};}
  else histogram[w]++;
}
return {max,worst,failures,n:histogram.reduce((a,b)=>a+b,0)};

})();
if(full.max!==139||full.n!==16777216||String(full.worst)!=="105,150,252,1")throw Error("four");
function pow(b,n){let v=1;for(;n;n>>=1,b=mul(b,b))if(n&1)v=mul(v,b);return v;}
const cube=Array.from({length:85},(_,i)=>pow(18,3*i));
if(new Set(cube).size!==85||cube.some(w=>zero(w,[53,1,45,1])))throw Error("cube");

const mul4=(a,b)=>mul(a,b,4),R=x=>((x<<1|x>>3)^(x|(x>>1|(x&1)<<3)))&15;
const T4=Array.from({length:16},(_,w)=>Array.from({length:16},(_,a)=>[0,1,2,3].reduce((m,i)=>m|(p[mul4(w,1<<i)&a]<<i),0)));
let rows=[], g4=Array.from({length:16},(_,i)=>i);
for(let h=0;h<=8;h++){
 rows.push(Uint16Array.from(g4,(_,a)=>g4.reduce((s,x,i)=>s|(p[x&a]<<i),0)));g4=g4.map(R);
}

const rot4=(x,r)=>((x>>r)|(x<<(4-r)))&15;
function kill(a,b,c,w,s,t){const L=T4[w]; return pop(rows[0][L[a]]^rows[1][rot4(L[b],s)]^rows[2][rot4(L[c],t)])===8;}
let bad=[];
for(let a=0;a<16;a++)for(let b=0;b<16;b++)if(T4.slice(1).every((_,i)=>!kill(a,b,1,i+1,0,0)))bad.push([a,b,1]);
const orbit=bad.flatMap(([a,b,c])=>T4.slice(1).map(L=>[L[a],L[b],L[c]]));
const phases=[];
for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(bad.every(([a,b,c])=>T4.slice(1).some((_,k)=>kill(a,b,c,k+1,i,j)))) phases.push([i,j]);

for(let a=0;a<16;a++)if(!T4.slice(1).some(L=>pop(rows[0][L[a]]^rows[1][L[1]])===8))throw Error("small pair");
const bank4=[[1,0,1],[4,0,1],[10,2,3]];
const ids=Array.from({length:240},(_,i)=>[(i%15)+1,(i/15|0)>>2,(i/15|0)&3]);
const max4=Math.max(...ids.map(v=>orbit.filter(z=>kill(...z,...v)).length));
if(String(bad)!=="5,9,1"||orbit.length!==15||max4!==7
 ||!orbit.every(z=>bank4.some(v=>kill(...z,...v))))throw Error("small repair");
console.log({full,max4,smallBad:bad});

```
