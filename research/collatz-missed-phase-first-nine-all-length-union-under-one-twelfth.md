# First nine Collatz landings: a simultaneous phase cover below 1/12

On the step-five missed cylinder x=507+512u, u=1 mod 3^14 and x≥27584393904123, consider fresh smaller-source joins at **any of the first nine marked landings** of the positive shortcut orbit, without a reverse-length cap and without requiring the rival to be square. They all occur in a single open ternary covering set of normalized Haar measure **less than 1/12** (outward-rounded bound 0.082151). This strengthens the [single-landing cover](https://github.com/eliottcassidy2000/math/blob/1dec76aca707fa1da094992cee64586c0aa059b6/research/collatz-step-five-missed-cylinder-dense-under-one-per-thousand.md) across the forward chain. It is not an integer natural-density bound.

The first nine parity bits are 110110110, verified at x=1019 and unchanged by adding multiples of 512. At landings 3, 6, and 9 the marked incoming edge is even, and the landing is 1 mod 3 because the completed block 110 sends n to (9n+5)/8. Odd inverse is impossible there, so **none** of those three landings admits a fresh incoming edge. At the six other landings the marked incoming edge is odd and freshness forces E first. These checks concern actual edges, not equality of table entries.

## Joint measure accounting on the same u

Use the carry-aware potential p·3^k·Q^(3/2) from the linked proof, with p the cylinder's normalized measure, k the valuation of its current inverse coefficient, and Q the supremum of the shifted seed-to-state ratio on eligible real/integer lifts. Stop a branch as soon as some eligible lift might be below x; count the entire ternary cylinder. All stopped cylinders at all six landings are recorded using the **same** coordinates u=r mod m, not independent phase clocks. Merge equal cylinders and delete those contained in a previously counted coarser cylinder. At the depth-44 frontier there are 237 distinct stopped keys before containment reduction, and 169 after it. Their combined measure is below 0.009979. Charge the unbounded future of each still-live frontier by its remaining budget and add, a union bound that requires no independence. No attempt is made to subtract overlaps involving those future budgets.

| Landing | Live states at depth 44 | Upper bound on remaining potential (rounded up) |
|---:|---:|---:|
| 1 | 428533 | 0.003022048 |
| 2 | 199404 | 0.000223023 |
| 3 | 0 | 0 |
| 4 | 524709 | 0.061297959 |
| 5 | 214739 | 0.000909697 |
| 6 | 0 | 0 |
| 7 | 328875 | 0.004917099 |
| 8 | 203666 | 0.001802492 |
| 9 | 0 | 0 |

The exact outward-rounded sum is 6508660476807703058038349340 divided by 2^96, less than 1/12. The cover is still dense by the step-five steering theorem. The step-four landing now accounts for most of the residual upper bound; refining that one frontier is the efficient next improvement. This does not cover the later orbit or imply that an unbounded search over integer seeds has the corresponding natural density.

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
 count=0;sum=0n;go(y,a,1n,m0,k,D,0);T.push([j0,count,sum,early.size]);
 }
 let distinct=[];for(let e of [...early.values()].sort((a,b)=>a[1]<b[1]?-1:a[1]>b[1]?1:0)){if(!distinct.some(([r,m])=>e[0]%m===r))distinct.push(e);}
 const hit=distinct.reduce((a,[r,m])=>a+cd(U*m0,m),0n);
 return {T,hit,distinct,total:hit+T.reduce((s,x)=>s+x[2],0n)};
}
const z=run(44);
if(z.distinct.length!==169||z.hit!==790580602198821284504890610n||z.total!==6508660476807703058038349340n||12n*z.total>=U)throw Error("joint budget");
```
