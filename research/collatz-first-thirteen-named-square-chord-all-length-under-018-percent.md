# Named square chords: first thirteen Collatz landings below 0.18%

On x=507+512u, u=1 mod 3^14, x≥27584393904123, fix any original depth-64 nondescending no-111 dyadic class. Count a smaller fresh source only when the **named raw chord** x+T^j(x) is square at the landing j it joins. The rival itself need not be square. Over j=1,...,13 and **all** finite reverse lengths, the joins are contained in a relative 3-adic cover of measure below **0.18%**.

This combines [Cauchy's first-nine square gate](https://github.com/eliottcassidy2000/math/blob/60b9d5a422743f59039b2f4b21bdcb0bd170c969/research/collatz-missed-phase-square-chord-first-nine-joint-under-four-per-thousand.md) with the [carry budget and two early dyadic cases](https://github.com/eliottcassidy2000/math/blob/f0eb84b08debda4f07d6671a3e386915c7b4c642/research/collatz-missed-phase-first-thirteen-joint-budget-under-277-per-ten-thousand.md). These are bounds on phase covers, not integer natural densities or a bound on the later orbit.

Write u=1+3^14 l. The two early dyadic cases are l=12 and 14 mod 16; set l=r+16v. Each chord is affine C+Dv in that same v. For k=v2(D), a necessary condition is that C be square mod 2^k. If C is nonzero mod 2^k, its valuation e must be even and its odd part must be 1 mod 2^min(3,k−e). The code also screens out any even incoming edge whose only alternative, the odd inverse, is illegal modulo 3.

| Forward parity word | Landings accepted by both gates | Upper bound |
|---|---|---:|
| 1101101101011 | 2, 5, 10, 12, 13 | 0.119249% |
| 1101101101101 | 2, 5, 8, 10, 11, 13 | 0.176345% |

In particular, the expensive step-four inverse tree disappears entirely. No retained tree has a stopping cylinder by reverse depth 42. Summing the remaining carry-aware budgets at that depth then bounds *all* deeper joins. The calculations use the same ternary register on each dyadic branch and do not assume independence of landing phases. Passing the dyadic gate does not itself imply a square in the integers.

```js
const min=27584393904123n,U=1n<<96n; let m0,X0,S0;
const cd=(a,b)=>(a+b-1n)/b;
function sr(n){if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
function root(a,b){let f=U*a/b;for(let i=0;i<6;i++)f=sr(U*f);if(!f)throw Error('insufficient precision');return f;}
if(cd(U*U*1000n**2n,1999n**2n*root(1000n,1999n))+cd(U*U*9n,12n*root(3n,2n))>=U)throw Error('superharmonic multiplier');
function val(a){let k=0;while(a%2n===0n){a/=2n;k++;}return k;}
function can2(C,D){
 const k=val(D),b=1n<<BigInt(k), c=C%b;
 if(!c)return true;const e=val(c);
 return e%2===0 && (c>>BigInt(e))%(1n<<BigInt(Math.min(3,k-e)))===1n;
}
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
 const can=can2(X0+S0*r0+y,S0*m0+a);if(!can||(!last&&y%3n!==2n))continue;
 count=0;sum=0n;go(y,a,r0,m0,k,D,0);T.push([j0,count,sum,early.size]);
 }
 let distinct=[];for(let e of [...early.values()].sort((a,b)=>a[1]<b[1]?-1:a[1]>b[1]?1:0)){if(!distinct.some(([r,m])=>e[0]%m===r))distinct.push(e);}
 const hit=distinct.reduce((a,[r,m])=>a+cd(U*m0,m),0n);
 return {T,hit,distinct,total:hit+T.reduce((s,x)=>s+x[2],0n)};
}
const b=run(42,12,13),c=run(42,14,13);
if(b.T.map(r=>r[0]).join()!=="2,5,10,12,13"||
   c.T.map(r=>r[0]).join()!=="2,5,8,10,11,13"||
   b.distinct.length||c.distinct.length||
   b.total!==94478671533896752487765590n||
   c.total!==139714755512216829998416233n||
   10000n*c.total>=18n*U)throw Error("square gate");
```
