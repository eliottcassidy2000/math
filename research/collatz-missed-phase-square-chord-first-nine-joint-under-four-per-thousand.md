# Square-chord fresh joins at the first nine landings occupy less than 0.4% of the missed ternary cylinder

Use the positive shortcut map and the missed cylinder x=507+512u, u=1 mod 3^14, x≥27584393904123, with y_j the jth forward landing. We ask for a **fresh smaller source at a landing j for which x+y_j is square**. The rival itself need not be square. Fresh means arriving at y_j via the other incoming edge. The [ordinary first-nine budget](https://github.com/eliottcassidy2000/math/blob/17e9bd3260597f88170d92902e10923bdae55159/research/collatz-missed-phase-first-nine-all-length-union-under-one-twelfth.md) and the later 127/64 potential both allow unmarked joins. The square requirement here is essential and removes the expensive fourth landing before running any reverse tree.

The first nine parity bits are 110110110, since the seed is fixed modulo 512. At landings 3, 6, and 9, the designated parent is even and the landing is 1 mod 3; it has no odd inverse, so no fresh join can exist there. At 1 and 4 the raw chords are
```
x+y_1 = 4(317+320u),
x+y_4 = 4(341+344u).
```
Both values inside parentheses are 5 mod 8, so neither chord can be square. In particular 5 and 7 are the next two possible marks around landing 6; the literal consecutive pair 5 and 6 has exactly the same fresh-join event as landing 5 alone.

This leaves landings 2, 5, 7, and 8. The calculation below deliberately **drops all remaining square constraints** and therefore bounds a superset. In the shared u coordinate, the union bound on all fresh smaller sources of arbitrary finite reverse length at those four landings is
```
302767082841872764670779525 / 2^96
= 0.003821457840668237... < 1/250.
```
There is no product of marginal probabilities. At cutoff 48 the four explored trees have no stopping cylinders at all, and the four exact frontier charges are:

| Landing | Live states at reverse length 48 | Charge numerator in units of 2^-96 |
|---:|---:|---:|
| 2 | 872193 | 14467690525034120225001813 |
| 5 | 739824 | 50073987564746568217913262 |
| 7 | 1093236 | 212550353912215645310961362 |
| 8 | 646337 | 25675050839876430916903088 |

## Why a finite frontier controls unbounded reverse length

As in [the carry-aware phase bound](https://github.com/eliottcassidy2000/math/blob/1dec76aca707fa1da094992cee64586c0aa059b6/research/collatz-step-five-missed-cylinder-dense-under-one-per-thousand.md), put weight p·3^k·Q^(3/2) on an inverse node of normalized ternary cylinder measure p, current slope valuation k, and Q the supremum of (x+1)/(z+1) on eligible positive lifts. Before hitting below x, z≥x. An even inverse increases z+1 by a factor at least 199/100. A legal odd inverse multiplies z+1 by 2/3, and costs a factor 1/3 in p·3^k, whether it consumes valuation or fixes a new ternary digit. The total child-to-parent weight is strictly less than (100/199)^(3/2)+(3/2)^(3/2)/3<1 or at most that sum. Once a prefix admits any hit it can be charged its entire cylinder, since then Q>1. The shifted ratio is fractional linear in the lift, so its supremum is the larger of the value at the least eligible lift and the limiting slope ratio. Replay rounds that ratio, the square root, and the final charge upward. The subunit factor above and finite-horizon union bounds control every later inverse path.

The conclusion is a relative **3-adic covering measure**, not a natural density bound for the infinite event, not a Pell triple-square result, and not a bound on later forward landings. The transfer from the [signed chord gate](https://github.com/eliottcassidy2000/math/blob/f701b847f8e7364cc2909ef4a28a4381b311808e/research/collatz-signed-raw-chord-exclusion-same-address.md) is to apply the named dyadic square test *before* paying for a ternary reverse tree.

```js
const min=27584393904123n, m0=3n**14n, U=1n<<96n;
const cd=(a,b)=>(a+b-1n)/b;
function sr(n){if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x*x===n?x:x+1n;x=y;}}
let T=[],early=new Map();let count=0,sum=0n,last;
function go(y,a,r,m,k,D,j){
 const X=507n+512n*r,S=512n*m,h=X>=min?0n:cd(min-X,S);
 const xn=X+S*h+1n,yn=y+a*h+1n;
 let [b,c]=xn*a>=S*yn?[xn,yn]:[S,a];
 if(j&&b>c){early.set(r+":"+m,[r,m]);return;}
 if(j===D){count++;const q=cd(U*b,c),root=sr(q*U);sum+=cd(q*root*m0*3n**BigInt(k),U*m);return;}
 if(j||last)go(2n*y,2n*a,r,m,k,D,j+1);
 if(!j&&last)return;
 if(k){
   if(y%3n===2n)go((2n*y-1n)/3n,2n*a/3n,r,m,k-1,D,j+1);
 }else{
   let i=0n;while((y+a*i)%3n!==2n)i++;
   go((2n*(y+a*i)-1n)/3n,2n*a,r+m*i,3n*m,0,D,j+1);
 }
}
function run(D){for(let j0=1;j0<=9;j0++){
 let y=1019n,a=512n*m0,k=14;for(let j=0;j<j0;j++){last=y%2n===1n;if(last){y=(3n*y+1n)/2n;a=3n*a/2n;k++;}else {y/=2n;a/=2n;}}
 if(![2,5,7,8].includes(j0))continue;
 count=0;sum=0n;go(y,a,1n,m0,k,D,0);T.push([j0,count,sum,early.size]);
 }
 let distinct=[];for(let e of [...early.values()].sort((a,b)=>a[1]<b[1]?-1:a[1]>b[1]?1:0)){if(!distinct.some(([r,m])=>e[0]%m===r))distinct.push(e);}
 const hit=distinct.reduce((a,[r,m])=>a+cd(U*m0,m),0n);
 return {T,hit,distinct,total:hit+T.reduce((s,x)=>s+x[2],0n)};
}


const q=run(48);
if(q.distinct.length||q.total!==302767082841872764670779525n||250n*q.total>=U)throw Error("square-chord union");
if(String(q.T.map(r=>r[1]))!=="872193,739824,1093236,646337")throw Error("frontier");
console.log(q.T.map(([j,n,s])=>[j,n,String(s)]),String(q.total));

```
