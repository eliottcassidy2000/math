# One bit swap repairs the late Rule 30 read pair (17,22)

At cyclic width eight, a [late-pair obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796975670070169) rules out independently chosen spatial rotations at times 17 and 22: the diagonal Walsh factors are nonzero for every row weight and every relative phase. Keep time 17 unchanged and swap bit positions 0 and 1 in the time-22 byte, **before** multiplication by the Nim weight. Then the full 255-weight bank works, and so does the explicit 78-weight subbank below. The input rows are unchanged and independent; there is no refresh between reads.

In fact the 28 possible plain swaps split exactly by circular distance: all eight distance-1 swaps and all eight distance-3 swaps repair the pair with full weights, and none of the distance-2 or distance-4 swaps does. Among the 224 compositions of a rotation and a single swap, precisely 128 repair the pair. Thus zero swaps fail even with different rotations on every row, while one fixed adjacent swap per second read is sufficient. This is a classification of one pair of times at one width, not a result about all late windows or the infinite seed.

## Exact Walsh reduction

Write \(A(x)=R^{17}(x)\), \(B(x)=R^{22}(x)\), and \(W(a,b)=\sum_x(-1)^{a\cdot A(x)+b\cdot B(x)}\). For fixed output permutation \(P\), the factor for weight \(w\) is \(W(L_w a,P^{\mathsf T}L_w b)\), where \(L_w\) is the transpose of multiplication by \(w\) in the ordinary bit pairing. For the full bank common scalar multiplication merely permutes weights, so it suffices to check \(b=1\) and the old-only representative \((1,0)\). For the 78-row certificate, check all 65,535 nontrivial pairs without using that normalization. In the rotation-only test the eight diagonal minimum magnitudes in **dual** phase order are \(8,16,4,4,8,208,4,4\); reversing phases gives the physical right-rotation order.

For the fixed adjacent swap (0,1), the minimum number of killers in the full bank is eight, attained at \((a,b)=(5,1)\). The full bank therefore tolerates any seven deletions and fails for a suitable deletion of eight weights. The translates of this eight-element killer set give the size lower bound \(\lceil255/8\rceil=32\) for any bank using this same fixed swap. The corresponding fractional optimum is exactly \(255/8\), since the constant \(1/8\) weights satisfy every constraint. Neither bound restricts a mixed bank of different swaps.

## Exact replay (JavaScript)

```js
const n=8,N=256,M=255,p=new Uint8Array(N);
for(let i=1;i<N;i++)p[i]=p[i>>1]^(i&1);
function mul(a,b,n=8){
 if(n===1)return a&b;
 let h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
const rr=(x,r)=>((x>>r)|(x<<(n-r)))&M;
const step=x=>rr(x,7)^(x|rr(x,1));

const T=Array.from({length:N},(_,w)=>{const B=Array.from({length:8},(_,i)=>mul(w,1<<i));return Uint8Array.from({length:N},(_,a)=>B.reduce((s,b,i)=>s|(p[a&b]<<i),0));});
let X=Uint8Array.from({length:N},(_,i)=>i);for(let j=0;j<17;j++)X=X.map(step);
let Y=X.slice();for(let j=0;j<5;j++)Y=Y.map(step);
const W=Array.from({length:N},(_,b)=>{
 const f=new Int16Array(N);for(let x=0;x<N;x++)f[X[x]]+=p[b&Y[x]]?-1:1;
 for(let d=1;d<N;d*=2)for(let t=0;t<N;t+=d*2)for(let x=t;x<t+d;x++){
 const a=f[x],b=f[x+d];f[x]=a+b;f[x+d]=a-b;
 }return f;
});
const diag=(map)=>{let q=0;const a=[];for(let b=1;b<N;b++)if(!W[map(b)][b]){q++;a.push(b);}return a;};
const survive=map=>{const bad=[];for(let a=0;a<N;a++)if(T.slice(1).every(L=>W[map(L[1])][L[a]]!==0))bad.push(a);return bad;};
const ex=(x,i,j)=>((x>>i^x>>j)&1)?x^(1<<i)^(1<<j):x;

const positive=[0,0,0,0,0];let total=0;
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)for(let r=0;r<8;r++)
 if(!survive(x=>ex(rr(x,r),i,j)).length){
  total++;if(!r)positive[Math.min(j-i,8-j+i)]++;
 }
const mins=Array.from({length:8},(_,r)=>Math.min(...Array.from({length:255},(_,b)=>Math.abs(W[rr(b+1,r)][b+1]))));
if(total!==128||String(positive)!=="0,8,0,8,0"||String(mins)!=="8,16,4,4,8,208,4,4")
 throw Error("classification");
const bank=[1,34,11,31,172,89,224,242,217,193,133,84,37,74,246,200,121,199,47,249,250,222,209,95,72,43,124,210,56,197,130,122,61,69,194,33,51,213,214,67,25,27,149,10,52,248,77,255,48,207,139,192,206,15,225,81,188,66,106,98,4,196,35,42,45,53,147,5,75,23,233,18,28,63,215,187,223,6];
const killed=(a,b,w)=>W[ex(T[w][b],0,1)][T[w][a]]===0;
const min=Math.min(...Array.from({length:256},(_,a)=>T.slice(1).filter((_,j)=>killed(a,1,j+1)).length),
 T.slice(1).filter((_,j)=>killed(1,0,j+1)).length);
if(min!==8||T.slice(1).filter((_,j)=>killed(5,1,j+1)).length!==8||bank.length!==78)throw Error("minimum");
for(let b=0;b<256;b++)for(let a=0;a<256;a++)
 if((a||b)&&!bank.some(w=>killed(a,b,w)))throw Error("bank");

```
