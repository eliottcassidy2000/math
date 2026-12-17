# Fresh joins at the first thirteen Collatz landings occupy under 2.77% of marked phases

On x=507+512u, u=1 mod 3^14, x≥27584393904123, retain any original depth-64 nondescending no-111 dyadic class. **All** fresh smaller-source joins, of any reverse length, into its first thirteen marked landings fit inside an open relative 3-adic cover of measure below **2.77%**. The previous [first-nine bound](https://github.com/eliottcassidy2000/math/blob/17e9bd3260597f88170d92902e10923bdae55159/research/collatz-missed-phase-first-nine-all-length-union-under-one-twelfth.md) was 8.22%; with the sharper potential the first nine are below 2.60%. Neither bound is an integer natural-density result. Compare the independent [forward late-time, free-dyadic estimate](https://github.com/eliottcassidy2000/math/blob/f73f21f681e25de73c652ec7d3fdd236cfc42dc3/research/ramanujan-collatz-uniform-late-join-forward-cutoff.md), which averages over free forward continuations rather than fixing one.

## Two dyadic cases, common ternary coordinates

Write u=1+3^14 l. The first thirteen parities depend only on l modulo 16, since x has nine already fixed low bits. If a word has 111 or falls below its seed, discard it; each observed strict drop used here persists across that dyadic cylinder since its slope is below one and the least eligible lift already drops. This leaves only l=12 or 14 mod 16, with parity words `1101101101011` and `1101101101101`. Use l=r+16v; this is a measure-preserving change of 3-adic coordinate, so the exact same cover in v applies after transport to any fixed finer dyadic class. For each case merge all stopped cylinders at all landings in that one v coordinate. Three common landings lack a fresh incoming edge (3, 6, 9); the extra absent landing is 11 in the first case and 12 in the other. No independence of landing phases is invoked.

## Budget at an exponent just below two

Let p be the cylinder measure, k the valuation of the reverse state's affine coefficient, and Q the supremum of (x+1)/(z+1) on eligible lifts. Keep budget p·3^k·Q^(127/64). On an unhit branch z≥x so the even inverse increases z+1 by a factor at least 1999/1000; the odd inverse multiplies z+1 by 2/3 exactly. The odd branch pays 1/3 through deterministic depth or one newly forced digit. Thus the child budget sum is at most the parent budget times `(1000/1999)^(127/64) + (3/2)^(127/64)/3 < 1`. These **uniform** factors apply individually before taking suprema. A pointwise inequality for the exact square potential alone would not justify summing separate suprema over seed heights. The listed inequality and each frontier contribution are certified with integer-only outward bounds: write q^(127/64)=q²/q^(1/64) and round the denominator downward through six integer square roots. Stop a path when any eligible lift may be smaller and charge its whole cylinder.

At reverse depth 42 there are 169 maximal stopped cylinders in each branch, with joint mass below 0.009979, before the remaining frontier potentials are charged. The exact total upper bounds in units of 2^−96 are 2148423358900599985413713104 and 2192698326573866411234548630 (about 2.712% and 2.768%). This is uniform in reverse depth, but still stops at the thirteenth marked forward landing; later landings can have new smaller-source joins.

```js
const min=27584393904123n,U=1n<<96n; let m0,X0,S0;
const cd=(a,b)=>(a+b-1n)/b;
function sr(n){if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
function root(a,b){let f=U*a/b;for(let i=0;i<6;i++)f=sr(U*f);if(!f)throw Error('insufficient precision');return f;}
if(cd(U*U*1000n**2n,1999n**2n*root(1000n,1999n))+cd(U*U*9n,12n*root(3n,2n))>=U)throw Error('superharmonic multiplier');
let T,early;let count=0,sum=0n,last;
function go(y,a,r,m,k,D,j){
 const X=X0+S0*r,S=S0*m,h=X>=min?0n:cd(min-X,S);
 const xn=X+S*h+1n,yn=y+a*h+1n;
 let [b,c]=xn*a>=S*yn?[xn,yn]:[S,a];
 if(j&&b>c){early.set(r+":"+m,[r,m]);return;}
 if(j===D){count++;sum+=cd(U*U*b*b*m0*3n**BigInt(k),c*c*m*root(b,c));return;}
 if(j||last)go(2n*y,2n*a,r,m,k,D,j+1);
 if(!j&&last)return;
 if(k){
   if(y%3n===2n)go((2n*y-1n)/3n,2n*a/3n,r,m,k-1,D,j+1);
 }else{
   let i=0n;while((y+a*i)%3n!==2n)i++;
   go((2n*(y+a*i)-1n)/3n,2n*a,r+m*i,3n*m,0,D,j+1);
 }
}
function run(D,pin,N){T=[];early=new Map();m0=pin===null?3n**14n:1n;X0=pin===null?507n:1019n+512n*3n**14n*BigInt(pin);S0=pin===null?512n:512n*3n**14n*16n;
const r0=pin===null?1n:0n;
for(let j0=1;j0<=N;j0++){
 let y=X0+S0*r0,a=S0*m0,k=14;for(let j=0;j<j0;j++){last=y%2n===1n;if(last){y=(3n*y+1n)/2n;a=3n*a/2n;k++;}else {y/=2n;a/=2n;}}
 count=0;sum=0n;go(y,a,r0,m0,k,D,0);T.push([j0,count,sum,early.size]);
 }
 let distinct=[];for(let e of [...early.values()].sort((a,b)=>a[1]<b[1]?-1:a[1]>b[1]?1:0)){if(!distinct.some(([r,m])=>e[0]%m===r))distinct.push(e);}
 const hit=distinct.reduce((a,[r,m])=>a+cd(U*m0,m),0n);
 return {T,hit,distinct,total:hit+T.reduce((s,x)=>s+x[2],0n)};
}
const live=[];
for(let r=0;r<16;r++){
 const S=8192n*3n**14n;let x=1019n+512n*3n**14n*BigInt(r);
 if(x<min)x+=S*cd(min-x,S);
 let y=x,A=1n,B=1n,w="",bad=false;
 for(let j=0;j<13;j++){
  if(y%2n){y=(3n*y+1n)/2n;A*=3n;w+="1";}else{y/=2n;w+="0";}B*=2n;
  if(w.endsWith("111")||(y<x&&A<=B))bad=true;
 }
 if(!bad)live.push(r+":"+w);
}
if(live.join()!=="12:1101101101011,14:1101101101101")throw Error("dyadic cases");
const a=run(42,null,9),b=run(42,12,13),c=run(42,14,13);
if(a.total!==2057954137571305197349035677n||
   b.total!==2148423358900599985413713104n||
   c.total!==2192698326573866411234548630n||
   10000n*c.total>=277n*U||b.total>=c.total||
   a.distinct.length!==169||b.distinct.length!==169||c.distinct.length!==169)throw Error("exact joint bounds");
```
