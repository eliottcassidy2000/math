# Gilbreath binary reset at depth 18 with an isolated gap of ten

Let a finite window of consecutive primes start above 7. Assume all ordinary gaps are at most 10, and every 19 consecutive gaps contain at most one gap of 10. Form the half-gap row and take successive adjacent absolute differences. **The row at depth 18 is binary, and every subsequent row is exact Pascal XOR.** This extends the [cap-eight depth-four reset](https://github.com/eliottcassidy2000/math/blob/c9891ccb036e47492f7d8337191ec8f3fbc4fa2c/research/hardy-gilbreath-cap-eight-four-fold-binary-reset.md) and the [height-three exclusion with one gap ten](https://github.com/eliottcassidy2000/math/blob/951bce5660171da76aa7940947d67dc6ba0af098/research/littlewood-gilbreath-one-gap-ten-thirteen-depth-fence.md): the remaining obstruction was height two, not height three.

## Exact necessary-wheel certificate

A depth-18 entry depends on precisely 19 half-gaps. Their word uses 1 through 4 and at most one 5. Start the residue mask for each of 3, 5, and 7 at all nonzero values. For each appended half-gap g, rotate the current mask forward by 2g modulo that prime and delete residue zero. An empty mask means *every* phase for the prime has hit a multiple; actual prime windows above 7 always survive. The possible phases are independent between the three primes by the Chinese remainder theorem. The recursion visits every surviving marked gap word exactly once, and computes the new right boundary by starting it at g and repeatedly taking the absolute difference against the corresponding old right-boundary value. The final entry of this boundary is the apex. For 18 and 19 half-gaps the independent triangular unfold recomputes all apices without using the streaming update:

| half-gap count | apex 0 | apex 1 | apex 2 | apex 3 through 5 |
|---:|---:|---:|---:|---:|
| 18 | 62,786 | 64,030 | 2 | 0 |
| 19 | 82,996 | 83,860 | 0 | 0 |

Every depth-18 cone therefore returns 0 or 1. Adjacent differences of 0/1 values are literally XOR on the next row, and induction gives the asserted reset. Equivalently the potential nonbinary cone cannot continue past 18 folds if it sees only one gap ten in its 19 inputs.

## Sharpness of the admissibility model vs actual primes

The two height-two survivors at depth 17 are reverses of one another:
```
1 2 1 5 4 3 2 3 3 4 3 3 2 3 4 3 3 2
```
The ordinary offsets span 102 and are admissible for every prime: they leave 1,1,1,1,1,1,3,4 starting phases for 2,3,5,7,11,13,17,19 respectively, and there are only 19 marked points. They are not asserted to be realized by primes. Under Dickson's conjecture for admissible linear forms, they each occur as consecutive prime windows: for every unmarked integer in the span choose a different prime larger than 102 and put the start in the class making that interloper divisible by its chosen prime. Those primes divide none of the forms for marked offsets in this progression. At primes not used for interloper constraints the original admissibility is preserved, since the progression step is a unit. Infinitely many simultaneous prime values then give the required consecutiveness and show that depth 18 would be sharp even on actual primes.

Unconditionally, a height-two entry survives at depth 11 on the actual consecutive-prime window from 1,225,061 to 1,225,127 with half-gap tape (3,3,3,4,3,2,1,5,1,3,3,2). The separate sieve below found no longer nonbinary actual cone through 20 million in a search for improving witnesses up to length 19. Thus the actual optimal universal reset depth is between 12 and 18. This is not a prime-2 boundary statement or a proof of the unrestricted Gilbreath conjecture.

## Exact replays

Finite certificate and independent apex calculation:
```js
function go(M=19){
 const P=[3,5,7], heap=[],tape=[],hist=Array.from({length:M+1},()=>Array(6).fill(0)),wit=[], tot=[];
 const rot=(mask,g,p)=>((mask<<g)|(mask>>(p-g)))&((1<<p)-1);
 function dfs(n,s,mask,v){
  hist[n][v]++;if(v>1&&s){(wit[n]??=[]).push(tape.slice());}
  
  if(n>=18){let v0=tape.slice();for(let k=n-1;k>0;k--)for(let j=0;j<k;j++)v0[j]=Math.abs(v0[j+1]-v0[j]);if(v0[0]!==v)throw Error('triangle mismatch');}
  if(n===M)return;
  for(let g=1;g<=4+(s?0:1);g++){
   const next=P.map((p,i)=>rot(mask[i],(2*g)%p,p)&~1);
   if(next.some(x=>!x))continue;
   tape.push(g);
   const old=heap[n],fresh=[g];
   for(let i=0;i<n;i++)fresh.push(Math.abs(old[i]-fresh[i]));
   heap[n+1]=fresh;
   dfs(n+1,s||g===5,next,fresh[n]);tape.pop();
  }
 }
 dfs(0,false,P.map(p=>(1<<p)-2),0);return [hist,wit];
}
function off(w){const D=[0];for(const g of w)D.push(D.at(-1)+2*g);return D;}
const [hist,wit]=go();
const T=[1,2,1,5,4,3,2,3,3,4,3,3,2,3,4,3,3,2];
if(String(hist[18])!=="62786,64030,2,0,0,0"||String(hist[19])!=="82996,83860,0,0,0,0")throw Error(hist);
if(wit[18].length!==2||String(wit[18][0])!==String(T)||String(wit[18][1])!==String(T.slice().reverse()))throw Error(wit[18]);
const counts=[2,3,5,7,11,13,17,19].map(p=>p-new Set(off(T).map(d=>d%p)).size);
if(String(counts)!=="1,1,1,1,1,1,3,4")throw Error(counts);
console.log(hist[18],hist[19],counts);

```

Actual prime scan:
```js
const N=20000000, p=new Uint8Array(N+1);
for(let j=2;j*j<=N;j++)if(!p[j])for(let k=j*j;k<=N;k+=j)p[k]=1;
let last=5,row=[],start=[],best=0,witness=null,checks=0;
for(let n=7;n<=N;n+=2)if(!p[n]){
 let g=(n-last)/2;
 if(g>5){row=[];start=[];}
 else{if(g===5){let k=row.lastIndexOf(5);if(k>=0){row=row.slice(k+1);start=start.slice(k+1);}}
 row.push(g);start.push(last);
 if(row.length>19){row.shift();start.shift();}
 for(let m=Math.max(2,best+1);m<=row.length;m++){
  let a=row.slice(-m);
  if(!a.includes(5))continue;
  checks++;
  for(let k=m-1;k>0;k--)for(let j=0;j<k;j++)a[j]=Math.abs(a[j+1]-a[j]);
  if(a[0]>1){best=m;witness=[start.at(-m),n,row.slice(-m),a[0]];}
 }
 }last=n;
}
console.log(best,witness,checks);
```
