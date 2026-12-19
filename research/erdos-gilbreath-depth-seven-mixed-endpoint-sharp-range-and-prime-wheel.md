# The strict depth-seven endpoint chambers have a sharp height fence

Start from [Hadamard's five normalized endpoint-only chambers](hadamard-gilbreath-prime-depth-endpoint-rigidity-and-seven-exceptions.md): the depth-seven apex has only endpoint coefficients modulo 7, as a linear identity on a strict sign chamber. For a positive integer apex at least q, the sharp half-gap ranges in those five classes, allowing the global sign of every row to vary, are
```
126+q, 84+q, 77+q, 98+q, 98+q
```
in the previous order. These are also sharp when the apex is a positive multiple of q, since the optimizing apex can be exactly q. Thus the purely integer minimum for apex divisible by 7 is 84. For a tuple of primes greater than 7 the mod-3 wheel excludes every such tape below range **91**. Range 91 actually passes all local prime obstructions; this is **not** a consecutive-prime realization.

## A dual bound that keeps the sign chamber

The first comparison is uniform, so the top half-gap range is the sum of the seven positive first-fold cells. Let y^(j) denote the positive row after fold j. In an oriented chamber fix one marked pivot p_j per row j=1,...,6. If W is the current weight row of length n with total s, telescoping the signed differences y_(i+1)−y_i=sign_i z_i gives
```
W·y = s y_(p_j) + sum_i sign_i ([i>=p_j] s − sum_(l<=i) W_l) z_i .
```
Start with W all ones. The certificate records the six resulting coefficients s, and the last scalar multiplying the apex. A nonnegative certificate lower-bounds the range by setting all six pivot values to one and the apex to q, whether or not those choices are feasible.

For each oriented word choose the pivots by backward integrating from apex one, at each row shifting the first minimum to one. The code below verifies that all 320 resulting coefficients arrays are strictly positive. In each of the five groups, the lower bound at q=1 is respectively 127,85,78,99,99, and the apex coefficient in every orientation is at least one. The five witness orientations [0,5,5,63,6] have apex coefficient one and keep every pivot feasible for every q>=1: their backward-integrated rows are coordinatewise nondecreasing with q. Thus those five lower envelopes are exact. The first comparison's sign only reverses the top half-gap row and cannot affect its range.

## Prime-wheel correction

At q=7, strictly positive dual coefficients permit exact enumeration by excess above each orientation's dual minimum. All range-below-91 tapes are the two attaining orientations of the third class (5 and 63), up to reversal and translation. Both fail modulo 3 for every possible initial prime and background half-gap residue. The first class that passes the wheel is the second, at range 91; an offset tape is
```
0,8,15,17,27,28,43,91.
```
For background half-gap b, write the nine prime offsets as 2jb+2 times the sum of the first j displayed offsets, j=0,...,8. There is a choice of (prime start, b) avoiding residues zero modulo 3, 5 and 7, checked below. By choosing b via CRT, the nine offset forms are admissible: primes larger than 9 cannot cover every residue with only nine offsets, and all offsets are even. This does not show the nine offsets are simultaneously prime, much less consecutive.

As a separate finite check, an odd-only sieve through 220,000,000 found 12,122,531 consecutive odd-prime windows of nine primes, of which 265 had strictly monotone half-gaps. None met both strict two-sign boundaries in every subsequent comparison row. The sieve is evidence only; the height certificate is exact independently of it.

## Exact certificate replay

```js
const words=[
"+++++++/++++++/+++++/++++/+++/++/+",
"+++++++/++-+--/+++++/++--/+++/++/+",
"+++++++/++-+--/++-++/++--/+++/++/+",
"+++++++/++--++/+++--/++--/+++/++/+",
"+++++++/++--++/++---/++--/+++/++/+"
].map(x=>x.split("/"));
const base=[126,84,77,98,98], win=[0,5,5,63,6];
function setup(S,m){
 const sg=S.map((z,j)=>[...z].map(ch=>(ch==="+"?1:-1)*(j>0&&((m>>(j-1))&1)?-1:1)));
 let y=[1];const p=[];
 for(let j=6;j>=1;j--){let a=[0];for(let k=0;k<y.length;k++)a.push(a.at(-1)+sg[j][k]*y[k]);p[j]=a.indexOf(Math.min(...a));y=a.map(v=>v-a[p[j]]+1);}
 let W=Array(7).fill(1),c=[];
 for(let j=1;j<=7;j++){
  let s=W.reduce((a,b)=>a+b);c[j]=s;let u=0;
  W=W.slice(0,-1).map((a,k)=>{u+=a;return sg[j][k]*((k<p[j]?0:s)-u);});
 }
 return {sg,p,c};
}
function row({sg,p},z,strict=true){
 let y=[z[7]],ok=true;
 for(let j=6;j>=1;j--){
  let a=[0];for(let k=0;k<y.length;k++)a.push(a.at(-1)+sg[j][k]*y[k]);
  y=a.map(v=>v-a[p[j]]+z[j]);if(y.some(v=>v<(strict?1:0)))ok=false;
 }
 let h=[0];for(const v of y)h.push(h.at(-1)+v);return ok?h:null;
}
function good(h,p){
 let c=[0];for(const v of h)c.push(c.at(-1)+2*v);
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)if(c.every((v,i)=>(a+2*i*b+v)%p!==0))return true;
 return false;
}
let best=Infinity;
for(let i=0;i<5;i++)for(let m=0;m<64;m++){
 const r=setup(words[i],m),c=r.c,z=Array(8),b=c.slice(1).reduce((a,v)=>a+v,0);
 if(c.slice(1).some(v=>v<1)||b<base[i]+1)throw Error("lower certificate");
 if(m===win[i]){
  if(b!==base[i]+1||c[7]!==1||!row(r,[0,0,0,0,0,0,0,1],false))throw Error("witness slope");
 }
 const min=[0,1,1,1,1,1,1,7],B=b+6*c[7];
 function f(j,left){
  if(j===8){const h=row(r,z);if(h&&[3,5,7].every(p=>good(h,p)))best=Math.min(best,h.at(-1));return;}
  const step=j===7?7:1;
  for(let a=0;a*c[j]*step<=left;a++){z[j]=min[j]+a*step;f(j+1,left-a*c[j]*step);}
 }
 if(B<=91)f(1,91-B);
}
if(best!==91)throw Error("prime wheel");
```
