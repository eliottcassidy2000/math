# Nine quartic tracks: exact completion portfolios and sharp temporal horizons

This extends [Euler's sharp span-32 census and forced pairs](https://github.com/eliottcassidy2000/math/blob/bef4396d6842eefde09cac8bbeaa2eee4f774a6f/research/gilbreath-quartic-nine-track-span-32-forced-thirteen.md). Work with (F(j)=j^4+3j), the four-prime base 3,5,7,11 and new prime 13. The five palettes are in the order below.

## A completion portfolio, not a preferred matching

Fix the four-prime intercept tuple. For each permissible four-mask union, record its uncovered offset set. If that set is empty there is already a checkpoint; otherwise an extra prime p can finish precisely when some such set lies in one residue r mod p and ( -b-r) is a value of (F) modulo p. The set of these residues is the completion portfolio (R_p). By CRT the four-prime intercept tuple and new intercept digit are independent. Thus every extra digit works iff no translate of (-R_p) lies in the missing image of (Fmod p). This applies to any polynomial and base wheel, and does not require that the four base primes follow a fixed matching.

At 13 the missing image is {2,5,6}. Four available completion residues automatically pass; three fail only if their negative is a translate of {2,5,6}; two pass exactly when their difference is one of ±2, ±5, ±6. An empty or singleton portfolio cannot pass. The same criterion prices the artificial restriction that 13 may finish *at most one* previously uncovered track, just by omitting complementary masks of size above one. This restriction still allows colliding offsets to be present in the actual divisibility pattern. It prohibits relying on 13 for both.

## Exact results

| Palette | Counts with 2,3,… completion residues over 1,155 base intercepts | Base intercepts failing if 13 may finish only one | First b with a unique checkpoint, and its j | Number of full intercepts with a unique checkpoint |
| --- | --- | ---: | --- | ---: |
| 0,2,4,6,14,20,24,30,32 | 56, 287, 252, 259, 168, 133 | 7 | 184, 3132 | 56 |
| 0,2,4,10,14,22,24,30,32 | 84, 161, 140, 378, 224, 119, 49 | 0 | 92, 8124 | 56 |
| 0,2,8,10,16,22,24,30,32 | 126, 98, 154, 273, 280, 196, 28 | 0 | 77, 7479 | 112 |
| 0,2,8,10,18,22,28,30,32 | 84, 161, 140, 378, 224, 119, 49 | 0 | 114, 12681 | 70 |
| 0,2,8,12,18,26,28,30,32 | 56, 287, 252, 259, 168, 133 | 7 | 601, 8436 | 49 |

No four-prime choice already finishes a palette. The two reflected outside palettes therefore need the multi-offset power of 13, each on exactly seven base intercepts, while the other three admit a uniform checkpoint even when that power is switched off. This strengthens a per-pair necessity test to a simultaneous prohibition of all multi-offset uses.

The worst-intercept checkpoint horizon of **each** palette is exactly **15,015** (surviving stretch 15,014), but reflection need not preserve the number of intercepts attaining that worst horizon. Counting signatures alone gives a wrong horizon census because distinct root residues can realize the same mask. For example the lexicographically first palette has one cover signature already at intercept 122, yet four actual checkpoint indices there. Without any extra prime the four-prime masks cannot finish these palettes, irrespective of time. A wheel checkpoint is a divisibility certificate, not a bound on actual Gilbreath heights or a claim of prime occurrence; to rule out simultaneous primality at a checkpoint assume all nine values exceed 13.

## Replay (Node.js)

```js
const Dall = [[0,2,4,6,14,20,24,30,32],[0,2,4,10,14,22,24,30,32],[0,2,8,10,16,22,24,30,32],[0,2,8,10,18,22,28,30,32],[0,2,8,12,18,26,28,30,32]];
const P=[3,5,7,11,13], Q=15015, H=511;
const E=P.map(p=>{let k=Q/p;for(let x=1;x<p;x++)if(k*x%p===1)return k*x;});
const image=new Set(Array.from({length:13},(_,j)=>(j**4+3*j)%13));
function check(D){
 const A=P.map((p,i)=>Array.from({length:p},(_,b)=>{
   const M=new Map();
   for(let j=0;j<p;j++){
    let mask=D.reduce((m,d,k)=>(j**4+3*j+b+d)%p?m:m|1<<k,0);
    if(!M.has(mask))M.set(mask,[]);
    M.get(mask).push(j*E[i]%Q);
   }return [...M];
 }));
 const hist={}, unique=[];let fail1=0;
 for(let b=0;b<1155;b++){
  const [W,X,Y,Z]=P.slice(0,4).map((p,i)=>A[i][b%p]);
  const R=new Set(), S=new Set();
  for(const [a] of W)for(const [c] of X)for(const [d] of Y)for(const [e] of Z){
   const left=H^(a|c|d|e);
   if(!left)throw Error("four-prime checkpoint");
   const tail=D.filter((_,i)=>left>>i&1).map(x=>x%13);
   if(tail.every(x=>x===tail[0]))R.add(tail[0]);
   if(tail.length===1)S.add(tail[0]);
  }
  hist[R.size]=(hist[R.size]||0)+1;
  const works=T=>Array.from({length:13},(_,c)=>c).every(c=>[...T].some(r=>image.has((26-c-r)%13)));
  if(!works(R))throw Error("not uniform");
  if(!works(S))fail1++;
 }
 for(let b=0;b<Q;b++){
  const [W,X,Y,Z,V]=P.map((p,i)=>A[i][b%p]);
  let n=0, j=null;
  for(const [a,u] of W)for(const [c,v] of X)for(const [d,w] of Y)for(const [e,x] of Z)
  for(const [f,y] of V)if((a|c|d|e|f)===H){
   n+=u.length*v.length*w.length*x.length*y.length;
   j=(u[0]+v[0]+w[0]+x[0]+y[0])%Q;
  }
  if(n===1)unique.push([b,j]);
 }
 return [Object.values(hist),fail1,unique[0],unique.length];
}
const expected=[[[56,287,252,259,168,133],7,[184,3132],56],[[84,161,140,378,224,119,49],0,[92,8124],56],[[126,98,154,273,280,196,28],0,[77,7479],112],[[84,161,140,378,224,119,49],0,[114,12681],70],[[56,287,252,259,168,133],7,[601,8436],49]];
if(JSON.stringify(Dall.map(check))!==JSON.stringify(expected))throw Error("census mismatch");
```
