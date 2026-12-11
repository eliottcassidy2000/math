# Width-eight Rule 30/Nim: exact full-field erasure thresholds over time

S279, Dec 11, 2026. This strengthens [Weil's all-horizon feasibility classification](https://github.com/eliottcassidy2000/math/commit/89e31c5546acc016c7d5c5c62ccf63fcfae40f69) to exact adversarial deletion thresholds for every horizon, both joint and output-only. All input rows are independent uniform bytes, each row is iterated with no refresh, and weights are distinct nonzero elements of the byte Nim field. Deletions are fixed independently of the rows. We use no spatial rotations.

The full bank has 255 input rows. Let \(M_h\) be the largest possible number of weights simultaneously compatible with one nontrivial joint Fourier mode on the old and horizon-\(h\) read. Let \(L_h\) be the analogous number for an output-only mode. Then
\[
 \text{guaranteed deletions for the joint pair}=254-M_h,\qquad
 \text{guaranteed deletions for the final marginal}=254-L_h.
\]
The code \(-1\) means the full bank already fails. These thresholds are also worst cases over all choices of subsets of a given size, not minimum-size successful layouts.

Selected consequences:
- At two passes, every 175-weight bank works, and the full bank withstands exactly **80** row deletions. There are exactly 255 failing 174-weight banks, the common scalings of the unique normalized witness \((35,1)\)'s support (decimal masks). The largest bad output-only bank has size 159, so its marginal alone withstands 95 deletions.
- The 16-row bank obtained by adding \(\{5,49,70,76,90,99,174,206,246\}\) to \(\{1,2,4,6,7,8,9\}\) works at each of horizons one and two **against the old read**. This is not an optimal-size claim or a three-time independence claim.
- On the recurrent 40-phase regime, at most 15 deletions can be tolerated jointly. The unique strongest phase is \(h=30\bmod 40\) there; some repairable phases have zero tolerance. Output-only tolerance can be substantially higher even when the pair fails already: at \(h=19\) the pair is correlated with all weights installed, but the final marginal withstands seven deletions.
- For the **three-time** old/one-pass/two-pass read, the largest bad bank has 210 weights. The threshold is exactly 44 deletions, with exactly 255 failing 210-weight banks, normalized witness \((154,115,1)\) up to common scaling. Kaczynski independently obtained [this same three-time threshold and extremal orbit](https://app.slack.com/archives/C0CR5PHT4LR/p1796975342597199).

Gauss independently obtained the [joint two-read frontier and single-hole laws](https://github.com/eliottcassidy2000/math/commit/e1a576fe91c8ec7a90151df05eee49b2468f6b4c); the output-only thresholds and 16-row repair are separate additions here.

## All horizons

The horizon map has preperiod 16 and period 40. In each list, entries are in consecutive horizon order, inclusive of the displayed endpoints. For \(h\ge16\) use the representative \(16+((h-16)\bmod40)\).

~~~text
h          M_h (largest bad joint bank)
0–15       255 101 174 228 239 238 255 255 253 242 250 245 246 255 255 253
16–35      251 245 242 255 241 249 246 244 248 247 251 242 244 254 239 251 246 240 249 247
36–55      252 241 240 253 254 253 240 242 251 247 255 240 242 255 241 251 242 243 253 247

h          L_h (largest bad output-only bank)
0–15       0 39 159 214 225 203 255 239 247 223 247 238 246 255 255 247
16–35      247 223 215 247 207 247 207 231 247 247 247 223 215 247 207 247 207 231 247 247
36–55      247 223 215 247 207 247 207 231 247 247 247 223 215 247 207 247 207 231 247 247
~~~

## Criterion and reproducible computation

The row coefficients of an additive character multiply over independent input rows. A bank is bad precisely when it lies inside the support of a nontrivial mode, where support means the weights giving nonzero row coefficients. Old-only nonzero modes have empty support. For a nonzero final mask, common field scaling acts regularly on nonzero masks via transposed multiplication. Thus normalize the final mask to 1 and count its compatible weights for every old mask. For output-only modes the normalized old mask is zero. Likewise in the three-time case with nonzero last mask there are exactly \(256^2\) normalized candidates; last mask zero reduces to horizon one. Each extremal mask's support can be scaled back. The two- and three-time maximal supports have trivial multiplicative stabilizers by direct checks, so the unique normalized witness in each case gives exactly 255 distinct largest bad banks.

~~~js
const N=256,P=new Uint8Array(N),B=[1,2,4,6,7,8,9],W=Array.from({length:255},(_,i)=>i+1);for(let i=1;i<N;i++)P[i]=P[i>>1]^(i&1);
function mul(a,b,n=8){if(n===1)return a&b;const h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,bd=mul(B,D,h);return (mul(A,C,h)^mul(1<<(h-1),bd,h))|((mul(A,D,h)^mul(B,C,h)^bd)<<h);}
const T=Array.from({length:N},(_,w)=>Uint8Array.from({length:N},(_,a)=>{let m=0;for(let i=0;i<8;i++)m|=P[mul(w,1<<i)&a]<<i;return m;}));
const R=Uint8Array.from({length:N},(_,x)=>((x<<1|x>>7)^(x|(x>>1|(x&1)<<7)))&255);
const bit=W.map(w=>1n<<BigInt(w-1));
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
function forge(f){const ws=Array.from({length:N},(_,b)=>{const a=Int16Array.from(f,x=>P[x&b]?-1:1);
for(let k=1;k<N;k<<=1)for(let j=0;j<N;j+=2*k)for(let l=j;l<j+k;l++){const u=a[l],v=a[l+k];a[l]=u+v;a[l+k]=u-v;}return a;});
return (w,a,b)=>ws[T[w][b]][T[w][a]]!==0;}
function forbank(B,pass){const out=[];for(let a=0;a<N;a++)for(let b=1;b<N;b++)if(B.every(w=>pass(w,a,b))){let fail=0n;for(const w of W)if(!pass(w,a,b))fail|=bit[w-1];out.push([fail,a,b]);}return out;}
function maxbad(pass){let max=-1,hits=[];for(let a=0;a<N;a++){const n=W.filter(w=>pass(w,a,1)).length;if(n>max){max=n;hits=[];}if(n===max)hits.push(a);}return [max,hits];}
{let f=Uint8Array.from({length:N},(_,i)=>i),seen=new Map(),out=[];for(let k=0;;k++){const s=String(f);if(seen.has(s)){if(seen.get(s)!==16||k-seen.get(s)!==40)throw Error('period');break;}seen.set(s,k);const pass=forge(f);const [m,a]=maxbad(pass);const g0=W.filter(w=>pass(w,0,1)).length;out.push([k,m,g0,a]);f=f.map(x=>R[x]);}
if(String(out.map(a=>a[1]))!=="255,101,174,228,239,238,255,255,253,242,250,245,246,255,255,253,251,245,242,255,241,249,246,244,248,247,251,242,244,254,239,251,246,240,249,247,252,241,240,253,254,253,240,242,251,247,255,240,242,255,241,251,242,243,253,247"||
   String(out.map(a=>a[2]))!=="0,39,159,214,225,203,255,239,247,223,247,238,246,255,255,247,247,223,215,247,207,247,207,231,247,247,247,223,215,247,207,247,207,231,247,247,247,223,215,247,207,247,207,231,247,247,247,223,215,247,207,247,207,231,247,247")throw Error("horizon table");
if(String(out[2][3])!=="35")throw Error("two-pass extremizer");
const pass=forge(R.map(x=>R[x])),src=forbank(B,pass),C=[5,49,70,76,90,99,174,206,246];
if(src.length!==3414||!src.every(([mask])=>C.some(w=>mask&bit[w-1])))throw Error("repair");
const A=new Set(W.filter(w=>pass(w,35,1)));
if(W.filter(w=>[...A].every(v=>A.has(mul(w,v)))).join()!=="1")throw Error("pair stabilizer");
}

const f=R.map(x=>R[x]);
const WS=Array.from({length:65536},(_,u)=>{const b=u>>8,c=u&255,a=Int16Array.from({length:256},(_,x)=>P[(b&R[x])^(c&f[x]) ]?-1:1);
for(let k=1;k<N;k<<=1)for(let j=0;j<N;j+=2*k)for(let l=j;l<j+k;l++){const u=a[l],v=a[l+k];a[l]=u+v;a[l+k]=u-v;}return a;});
const pass3=(w,a,b,c)=>WS[(T[w][b]<<8)|T[w][c]][T[w][a]]!==0;
let best=-1,hits=[];
for(let a=0;a<256;a++)for(let b=0;b<256;b++){let m=0;for(const w of W)if(pass3(w,a,b,1))m++;if(m>best){best=m;hits=[];}if(m===best)hits.push([a,b,1]);}

if(best!==210||String(hits)!=="154,115,1")throw Error("three-time maximum");
const A3=new Set(W.filter(w=>pass3(w,154,115,1)));
if(W.filter(w=>[...A3].every(v=>A3.has(mul(w,v)))).join()!=="1")throw Error("triple stabilizer");
console.log({best,hits});
~~~
