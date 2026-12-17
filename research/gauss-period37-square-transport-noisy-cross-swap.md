# One bad wire consumes the whole square-transport discount

For the two perfect unordered period-37 frames, audit a possibly swapped cross-sheet name pair or certify no change. [Clean pooled audits](https://github.com/eliottcassidy2000/math/blob/29bce2a1bd0d0325caaa7faac049b47059ecdd6b/research/gauss-period37-cross-swap-pooled-audit.md) require only nine physical wires if Frobenius squared permutes the wires, versus 18 under full Frobenius. [Euler's full Frobenius audit](https://github.com/eliottcassidy2000/math/blob/d69c4513c7d5b47db6e11e1136c783a39f0bc161/research/gilbreath-period37-cross-swap-two-error-permuted-audit.md) reaches distance six with 18 wires.

**Sharp square-action budget:** nine wires still suffice for one erasure. At every required Hamming distance from 3 through 6, exactly 18 are needed. In particular the first wrong report costs nine more physical wires, and a second wrong report costs nothing beyond that. This concerns trusted XORs of the calibration with wrong/erased *audit wire reports*, not errors in quadrilateral locations or signs.

Let the 18 sites be ordered by Frobenius, beginning at 1. A legal even XOR mask has even total parity across both nine-site orbits. Under Frobenius squared its orbit has length 1, 3, or 9. Summing all wire values in such an orbit always vanishes on a legal difference of two swap states: the sum of orbit masks is constant on each nine-cycle, and the two constants agree since the mask is even and orbit length is odd. A difference of two swap states is itself even. Thus a clean injective bank already has distance at least two.

For the lower bound at distance three, keep only differences invisible to *every* short orbit. All masks of period dividing three under the square action are 6-bit words repeated three times, with even seed. Compress a state difference by XORing its three 6-bit slices: invisibility means this vector is 0 or 63. There are 73 such nonzero differences in gauge 70844 and 70 in gauge 105457. A bank below 18 wires contains at most one genuine nine-orbit. Exhaustion of all 14,560 even nine-orbits shows that their **best** minimum distance on these short-blind differences is exactly two, for each calibration. Short orbits of any multiplicity cannot repair that. For the upper bound take Euler's full orbit of mask 2959, which remains a valid permuted bank for the square action, now as two nine-orbits. Its distance is six for each gauge.

The replay below uses XOR differences of exactly the zero state and the 80/77 allowed cross-sheet pairs. It does not maximize over unrestricted pairs of slips.

```js
const gs=[70844,105457];
const cyc=[1];while(cyc.length<18){let i=2*cyc.at(-1)%37;cyc.push(Math.min(i,37-i));}
function deg(x){return 31-Math.clz32(x)}
function mod(x,p){for(let k=deg(x)-deg(p);k>=0;k=deg(x)-deg(p))x^=p<<k;return x}
function mul(x,y){let z=0;for(;y;y>>=1,x<<=1)if(y&1)z^=x;return z}
const fact=[3,7,73];
function swaps(g){let out=[0];for(let i=0;i<18;i++)for(let j=i+1;j<18;j++)if(((g>>(cyc[i]-1)^g>>(cyc[j]-1))&1)===1)out.push((1<<i)^(1<<j));return out;}
function full(g,det=false){
 const E=swaps(g),answers=[];
 for(let a=0;a<=1;a++)for(let b=0;b<=2;b++)for(let c=0;c<=2;c++){
 let D=1;for(const [j,k] of [[0,a],[1,b],[2,c]])for(let i=0;i<k;i++)D=mul(D,fact[j]);
 let V=E.map(x=>mod(x,D)),d=deg(D);
 if((det?V.slice(1).every(y=>y!==0):new Set(V).size===E.length))answers.push([d,a,b,c,D]);
 }
 return answers.sort((a,b)=>a[0]-b[0])
}
function sq(g,det=false){
 const E=swaps(g);
 const E2=E.map(x=>{let a=0,b=0;for(let i=0;i<9;i++){a|=(x>>(2*i)&1)<<i;b|=(x>>(2*i+1)&1)<<i;}return [a,b]});
 const arr=fact.map((f,j)=>{
 let d=deg(f), options=[["none",0,0],["all",0,2*d],["b",0,d],...Array.from({length:1<<d},(_,k)=>["line",k,d])];
 options=options.filter(([t,k])=>j!==0||t==="none"||(t==="line"&&k===1));
 const cols=E2.map(([a,b])=>[mod(a,f),mod(b,f)]);
 return options.map(([t,k,h])=>[t,k,h,cols.map(([a,b])=> t==="none"?0:t==="all"? a^(b<<d):t==="b"?b:a^mod(mul(k,b),f))]);
 });
 const answers=[];
 for(const a of arr[0])for(const b of arr[1])for(const c of arr[2]){
 const h=a[2]+b[2]+c[2], V=E.map((x,i)=>a[3][i]^(b[3][i]<<a[2])^(c[3][i]<<(a[2]+b[2])));
 if((det?V.slice(1).every(y=>y!==0):new Set(V).size===E.length))answers.push([h,a.slice(0,3),b.slice(0,3),c.slice(0,3)]);
 }
 return answers.sort((a,b)=>a[0]-b[0]);
}

function pc(x){let s=0;for(;x;x&=x-1)s++;return s}
const rot=(x,k)=>((x<<k)&262143)|(x>>(18-k));

function blind_scan(g){
 const E=swaps(g),D=[...new Set(E.flatMap((x,i)=>E.slice(i+1).map(y=>x^y)))];
 const B=D.filter(d=>{const e=(d^(d>>6)^(d>>12))&63;return e===0||e===63});
 const par=new Uint8Array(1<<18);for(let i=1;i<par.length;i++)par[i]=par[i&(i-1)]^1;
 let cnt=0,best=0;
 for(let x=1;x<1<<18;x++)if(!par[x]){
 let A=[x],y=rot(x,2);while(y!==x){A.push(y);y=rot(y,2)}
 if(A.length!==9||x!==Math.min(...A))continue;cnt++;
 let m=9;for(const d of B){let z=0;for(const a of A)z+=par[a&d];m=Math.min(z,m);if(m===0)break}
 best=Math.max(m,best);
 }
 const O=[2959];while(O.length<18)O.push(rot(O.at(-1),1));
 const witness=Math.min(...D.map(d=>O.reduce((s,a)=>s+par[a&d],0)));
 return [B.length,cnt,best,witness];
}
const assert=require('node:assert/strict');
assert.deepEqual(gs.map(blind_scan),[[73,14560,2,6],[70,14560,2,6]]);
```
