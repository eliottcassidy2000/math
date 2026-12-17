# The earliest no-111 square chord first admits a square rival at length 13

For the [earliest raw-square chord without 111](https://github.com/eliottcassidy2000/math/blob/8e08c110880f1388633c14b15c1659ecdbbdae7b/research/collatz-first-pre-drop-raw-square-exact-shortcut-four.md), write n=(16q²−23)/43, y=(27q²+23)/43, q>0 and q≡±17 mod 43. The seed reaches y with parity word 1101; the chord n+y=q² is reached at forward step four, before any drop. **No smaller square enters by a fresh edge in twelve or fewer shortcuts.** At thirteen, exactly one reverse word works, 0011110111101 in order from y backwards. Here 0 means the even inverse and 1 the odd inverse. This concerns the 1101 chord family, not the separate unrestricted 1111 branch.

## Exact two-ray classification

The word gives m²=(221184q²−1357047)/(43·3⁹). The equivalent norm equation is
```
X²−86Y²=100522,   X=128q, Y=27m.
```
Reduce by ε=10405+1122√86 to [√(100522/ε),√(100522 ε)). The norm bound |Y|≤√(20810·100522/86) leaves exactly 404±27√86. Read the unit map mod 297216, imposing X≡2176 or 3328 mod 5504 and Y≡27 mod 54. Its period on each representative is 24768. There are 86 hits each: exponents **225 mod 288** on 404−27√86 and **63 mod 288** on 404+27√86. On the positive rays use respectively j=225+288t or j=63+288t, t≥0. The seed grows as a constant times ε^(2j), so the count of these first-length seeds up to B is log(B)/(288 log ε)+O(1). The first positive witness is specified compactly by (404+27√86)ε^63; its larger seed has 545 digits, and the replay compares both actual orbits. Integral sources give the correct inverse parity automatically: any odd denominator introduced at an earlier inverse step cannot disappear under later steps.

## Exact exclusion

A minimal square rival starts odd, since from an even square ≥4 the first two forward halvings remove a factor of four and leave a smaller square. Both of those steps alone would start above n if they reached y>n. Thus the inverse word ends in 1. Its first bit is 0 because the certified main path entered y on an odd step. Recursively track the exact affine numerator a q²+b over 43·3^s. Before solving the norm, reject a whole word if the height inequality for a smaller source fails at q²≥289, or the source cannot be 1 mod 8. For each remaining word the replay reduces its norm equation and checks the full modular cycle of every reduced representative. Counts of words entering the norm test at lengths 7,…,13 are 1,1,1,7,8,9,46; no shorter words reach that test. Only the named word survives. This is a finite word exclusion over *all* q in the family, not a search with an upper bound on q.

```js
function isqrt(n){if(n<0n)return -1n;if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
function unit(D){const a0=isqrt(D);if(a0*a0===D)return null;let m=0n,d=1n,a=a0,x0=0n,x=1n,y0=1n,y=0n;for(let k=1;k<=10000;k++){[x0,x]=[x,x*a+x0];[y0,y]=[y,y*a+y0];if(x*x-D*y*y===1n)return[x,y,k];m=d*a-m;d=(D-m*m)/d;a=(a0+m)/d;}return null;}
const abs=x=>x<0n?-x:x,mod=(x,m)=>(x%m+m)%m,gcd=(x,y)=>y?gcd(y,x%y):x;
function normWords(L,s,B){
 const f=L%2?6n:3n,K=f*3n*2n**BigInt(Math.floor(L/2)),J0=3n**BigInt(Math.floor(s/2));
 const D0=f*43n*(s%2?3n:1n),D=s%2?D0/9n:D0,J=s%2?3n*J0:J0,C=-f*B;
 if(!C)return [];
 const [a,b]=unit(D),cap=isqrt(2n*a*abs(C)/D)+1n,mx=43n*K,my=2n*J,M=mx/gcd(mx,my)*my;
 const out=[];for(let Y=-cap;Y<=cap;Y++){const Z=C+D*Y*Y,X0=isqrt(Z);if(X0<0n||X0*X0!==Z)continue;
 for(const X of X0?[X0,-X0]:[0n]){
  if(X>=0n&&Y<0n&&X*X<=D*Y*Y||X<0n&&Y<=0n||X<0n&&Y>=0n&&X*X>=D*Y*Y||!X&&!Y)continue;
  let x=mod(X,M),y=mod(Y,M),j=0;const x0=x,y0=y;let hits=[];
  do{if((x%mx===17n*K||x%mx===26n*K)&&y%my===J)hits.push(j);[x,y]=[mod(a*x+D*b*y,M),mod(b*x+a*y,M)];j++;}while(x!==x0||y!==y0);
  if(hits.length)out.push([X,Y,D,C,K,J,a,b,j,hits]);
 }}return out;
}
function scan(H){
 let R=[[27n,23n,43n,"",0]], out=[];
 for(let L=1;L<=H;L++){
  const S=[],found=[];let m=0;
  for(const [A,B,D,w,s] of R)for(let b=0;b<(L===1?1:2);b++){
   let a=2n*A,c=2n*B-(b?D:0n),d=D*(b?3n:1n),v=w+b,h=s+b;
   S.push([a,c,d,v,h]);if(!b)continue;
   const delta=43n*a-16n*d, constt=43n*c+23n*d;
   if(delta>=0n&&delta*289n+constt>=0n)continue;
   if(L>=3&&mod(c,8n)!==d%8n)continue;
   m++;const z=normWords(L,h,c);if(z.length)found.push([v,z]);
  }
  out.push([L,m,found]);if(found.length)return out;R=S;
 }
 return out;
}
const a=scan(13);
if(a.slice(0,12).some(z=>z[2].length)||String(a[12][2].map(z=>z[0]))!=='0011110111101')throw Error('length');
const Q=86n,C=100522n,M=297216n,step=(x,y)=>[10405n*x+96492n*y,1122n*x+10405n*y];let count=0;
for(let y=-isqrt(20810n*C/Q)-1n;y<=isqrt(20810n*C/Q)+1n;y++){
 const x=isqrt(C+Q*y*y);if(x*x!==C+Q*y*y)continue;
 if(x!==404n||abs(y)!==27n)throw Error('reduced reps');
 let [u,v]=[mod(x,M),mod(y,M)],i=0,h=[];
 do{if((u%5504n===2176n||u%5504n===3328n)&&v%54n===27n)h.push(i);[u,v]=step(u,v).map(z=>mod(z,M));i++;}while(u!==mod(x,M)||v!==mod(y,M));
 if(i!==24768||h.length!==86||h.some((j,k)=>j!==(y<0n?225:63)+288*k))throw Error('reduced clock');count++;
}
if(count!==2)throw Error('orbit count');
let X=404n,Y=27n;for(let j=0;j<63;j++)[X,Y]=step(X,Y);
const q=X/128n,m=Y/27n,n=(16n*q*q-23n)/43n,y=(27n*q*q+23n)/43n,T=x=>x%2n?(3n*x+1n)/2n:x/2n;
let p=m*m,w=n,s='',v='';for(let i=0;i<13;i++){s=p%2n+s;p=T(p);}for(let i=0;i<4;i++){v+=w%2n;w=T(w);if(w<n)throw Error('drop');}
if(p!==y||w!==y||s!=='0011110111101'||v!=='1101'||m*m>=n||q*q!==n+y)throw Error('witness');

```
