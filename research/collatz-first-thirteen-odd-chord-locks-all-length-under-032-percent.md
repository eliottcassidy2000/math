# First thirteen Collatz landings: odd chord locks and length 45

Use shortcut T, seed x=507+512u, missed phase u=1 mod 3^14, x≥27584393904123, and the depth-64 nondescending no-111 corridor. Keep the original fresh-edge and named-square-chord conditions: a smaller source must join by a different incoming edge, at a landing Y for which x+Y is itself an integer square. The source need not be square.

## Odd locks and exact carry replay

In the [earlier two-word cover](https://github.com/eliottcassidy2000/math/blob/e039470e046dcb2e75e97667a1e546ceb6fa1e03/research/collatz-first-thirteen-named-square-chord-all-length-under-018-percent.md), add the constant chord locks from the [late-corridor analysis](https://github.com/eliottcassidy2000/math/blob/0484587887d23ae11e6129e89608a2ea960155f4/research/collatz-depth64-corridor-first-late-dyadic-square-candidate-by-eighteen.md). If Y=(Ax+C)/B with B=2^j and an odd prime p divides A+B, then x+Y=C/B mod p for every x. Multiplying C by B gives the same square class as dividing by B. These tests are uniform in all the finer dyadic and ternary lifts:

| Word | Permanently rejected by odd locks among the former gates | Retained | All-length relative ternary cover at depth 45 |
|---|---|---|---:|
| 1101101101011 | 2 (p=13) | 5, 10, 12, 13 | <0.031005% |
| 1101101101101 | 2 (p=13), 11 (p=8609), 13 (p=5) | 5, 8, 10 | <0.008379% |

The depth-45 replay finds no stopped cylinder on either branch. Hence an actual smaller fresh rival with a named integer-square chord must take at least 46 inverse steps at these landings. The carry budget at the live frontier bounds all subsequent inverse lengths and requires no independence across landings. This is a ternary measure of a cover, not the density of all integer lifts or a descent theorem.

## What adding a square source changes

Strip final EE pairs from a reverse word ending in a smaller square, to remove factors of four. This does not change the incoming edge at the landing, and cannot remove the entire word since an all-E word is noncontracting. The remaining square is odd. Write E(z)=2z, O(z)=(2z−1)/3; among the final three letters only OEO can give residue 1 mod 8. That suffix sends w to (8w−7)/9, so it is legal precisely at w=2 mod 9; the endpoint is an integer square precisely at w=2+9 t(t+1)/2 for integer t≥0, and smaller than x precisely at w<(9x+7)/8.

The ternary slope before that suffix is a unit for every prefix possibly giving a smaller square here. Indeed, with P reverse steps and o odd inverses, placing the even moves last minimizes w (EO gives (4w−1)/3 and OE gives (4w−2)/3). The minimum is 2^P(Y+1)/3^o−2^(P−o). For P≥37, o≤23 and Y≥x≥27584393904123, this exceeds (9x+7)/8: use 2^37/3^23>1.45 and (3/2)^23<12000. Here P≥43 by the length exclusion. Each retained landing has initial slope valuation 14+number of forward odds ≤23, so at least 24 legal O's exhaust deterministic ternary digits and leave unit slope on the refined cylinder.

On each such fixed prefix cylinder, before imposing its real-height inequality, the OEO suffix retains exactly 1/9 of the phases, and its endpoint ranges with unit ternary slope on that subcylinder. Squares in Z_3 have measure sum_(m≥0) 1/3^(2m+1) =3/8. Thus the exact local price is 1/24 per fixed long prefix. It is NOT a blanket factor on the all-length union: different prefixes can re-use the same addresses, and the stopped height budget is not a sum over terminal words.

## Pell versus a split conic

At any j≥5, 2^j+3^a is nonsquare for every integer a≥0. If a is even and S²=2^j+3^a, the factors S±3^(a/2) are powers of two with gcd 2, giving 3^(a/2)=2^(j−2)−1, impossible mod 8. If a is odd, reduce mod 3 to get j even. The coprime factors S±2^(j/2) are powers of three, so 3^a=2^(j/2+1)+1, again impossible mod 8. The only square cases with j≥1 and 0≤a≤j are (j,a)=(3,0),(4,2), by checking those four small j. In particular all retained landings are nonsplit: the chord slope is (2^j+3^a)/2^j, whereas the square-source slope for any fixed reverse word is of the form 2^m 3^n with possibly negative exponents. The odd prime of odd valuation in 2^j+3^a is neither 2 nor 3, so no fixed-word slope ratio is a rational square. Moving to another reverse word never removes this obstruction; a constant finite-character label on a chosen Pell ray does not make the conic split. This is not an obstruction to a solution of the nonsplit conic.

## Exact replay (Node/JS)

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

function canOdd(A,B,C,j){
  for(let p=3n;p<=A+B;p+=2n) {
    if((A+B)%p!==0n)continue;
    let prime=true;for(let d=3n;d*d<=p;d+=2n)if(p%d===0n){prime=false;break;}
    if(!prime)continue;
    let x=C%p;if(!x)continue;
    x=x*(B%p)%p; // B and 1/B have the same square class
    let y=1n,z=x,n=(p-1n)/2n;
    while(n){if(n%2n)y=y*z%p;z=z*z%p;n/=2n;}
    if(y!==1n)return false;
  }
  return true;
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
 const can=can2(X0+S0*r0+y,S0*m0+a);let A=1n;for(let i=14;i<k;i++)A*=3n;const B=2n**BigInt(j0),C=B*y-A*(X0+S0*r0);if(!can||(!last&&y%3n!==2n)||!canOdd(A,B,C,j0))continue;
 count=0;sum=0n;go(y,a,r0,m0,k,D,0);T.push([j0,count,sum,early.size]);
 }
 let distinct=[];for(let e of [...early.values()].sort((a,b)=>a[1]<b[1]?-1:a[1]>b[1]?1:0)){if(!distinct.some(([r,m])=>e[0]%m===r))distinct.push(e);}
 const hit=distinct.reduce((a,[r,m])=>a+cd(U*m0,m),0n);
 return {T,hit,distinct,total:hit+T.reduce((s,x)=>s+x[2],0n)};
}

const b=run(45,12,13),c=run(45,14,13);
if(b.T.map(r=>r[0]).join()!=="5,10,12,13"||
   c.T.map(r=>r[0]).join()!=="5,8,10"||
   b.distinct.length||c.distinct.length||
   b.total!==24564192543885037273547673n||
   c.total!==6637755670899103196767545n||
   100000000n*b.total>=31005n*U||
   100000000n*c.total>=8379n*U)throw Error("odd-locked depth-45 budget");
```
