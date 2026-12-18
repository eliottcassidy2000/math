# Cap-291 hub: four and five returns survive their banks; six meet a unique two-prime obstruction

Use the [same named hub and its five factor blocks](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md), and the [depth 1–3 definition of the individually permissive bank](https://github.com/eliottcassidy2000/math/blob/13e0fe85a352c9b949aa7d82cd4e281a6651bc6b/research/gilbreath-hub-global-joint-prime-banks-depth123.md). For a fixed depth, retain every prime that by itself admits some word of that depth. The exact count of physical return sequences that pass the whole remaining bank is:

| Full returns | Sequences |
| ---: | ---: |
| 1 | 0 (29 and 43 already conflict) |
| 2 | 32 |
| 3 | 14,444 |
| 4 | **83,506** |
| 5 | **164,224** |
| 6 | **0** |

This is not a monotone prefix count: removing primes that are no longer individually permissive changes the target. Nor is it prime realization. For example, primes 17, 19 and 23 already prevent a complete return when applied individually to the original wheel; they are left out of the depth-specific question.

## The six-return obstruction is visible on two named choice blocks

The only incompatible pair among the full six-return bank is **199 and 223**. Number the choice blocks within each return from 1 through 5, and alternatives within a block from 0. It is enough to inspect the fourth block of the third return and the first block of the fourth return:

| prime | viable initial phase | return 3, block 4 | return 4, block 1 |
| ---: | ---: | :--- | :--- |
| 199 | 25 | {0} | {0,1,2} |
| 199 | 186 | {0,1} | {2} |
| 223 | 164 | {1} | {0} |

The phase 25 fails the first comparison and phase 186 fails the second. Neither block alone suffices, and each prime has nonempty boxes. In the original one-return 29–43 obstruction one block suffices; here the obstruction branches with the marked prime phase. CRT can synchronize scalar phases, but not produce a physical route common to these boxes.

## Why the count is exact

The offset advance 60,060 from one complete return to the next does not depend on the block choices. Fixing a residue r modulo p makes each block independent: delete its alternative if any physical endpoint on it hits zero. Deterministic blocks exclude r entirely if they hit zero. A prime therefore admits a union of product boxes, indexed by r. For each coordinate-choice pair store a bitset of the phases whose boxes contain it. Every partial assignment retains precisely the intersection of these masks at each prime. A branch with an empty mask cannot be repaired. At all other branches assign one of the still-available alternatives; each complete physical assignment is counted once, even if many phases certify it. The variable selection heuristic does not change the count.

For pair incompatibility, instead fix one box of the first prime at a time. In a given block, take the union of masks at the second prime for all choices in that box. Intersect across coordinates. A phase in the result proves the boxes have a common word, since at fixed phases choices factor. Every prime larger than 180m+1 is automatic for m returns, because a word then has fewer physical endpoints than residues. This also makes the uniqueness statement about the bad pair global.

This is a concrete arithmetic-gluing analogy to the [hidden mixed direction / signed sieve covers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/signed-sieve-bipartite-covers.md): retain the common physical choice coordinates, not just the individual phase counts. It supplies no positivity or descent for an absolute shtuka, and does not prove Gilbreath.

## Replay

Run the exact `shortest` graph from the [symmetric-return note](https://github.com/eliottcassidy2000/math/blob/34d11b31e02a438b1ae0af3c2fa379cad1afbaa6/research/gilbreath-symmetric-return-gauge-and-exact-shortest-cycles.md), with `A,B,all:comps` included in its return object, and the [block compiler](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md) down through its construction of `blocks` (stop before the histogram). Then run:

```js
const B=blocks.filter(b=>b.length>1), D=blocks.filter(b=>b.length===1).flat(2);
const P=[];for(let p=2;p<=1081;p++)if(P.every(q=>p%q))P.push(p);
function bankByDepth(m){
 let bank=[];
 for(const p of P.filter(p=>p>13&&p<=180*m+1)){
  const A=Array.from({length:5*m},(_,i)=>Array(B[i%5].length).fill(0n));let F=0n,upper=0;
  for(let r=0;r<p;r++){
   if(Array.from({length:m},(_,j)=>D.some(o=>(r+60060*j+o)%p===0)).some(Boolean))continue;
   const C=A.map((z,i)=>B[i%5].map((u,k)=>u.every(o=>(r+60060*Math.floor(i/5)+o)%p!==0)?k:-1).filter(k=>k>=0));
   if(C.some(x=>!x.length))continue;const bit=1n<<BigInt(r);F|=bit;upper+=C.reduce((a,b)=>a*b.length,1);
   C.forEach((z,i)=>z.forEach(k=>A[i][k]|=bit));
  }
  if(F)bank.push({p,A,F,upper});
 }
 bank.sort((a,b)=>a.upper-b.upper);
 return bank;
}
function solve(m){
 const bank=bankByDepth(m);
 const restricted=bank.slice(0,12);
 const full=bank.map(x=>x.F);const src=bank[0];let n=0, calls=0, first, orders=Array.from({length:5*m},(_,i)=>i);
 const val=orders.map(()=>-1);
 function go(R,U){
  calls++;
  if(!U.length){n++;first??=val.slice();return}
  let j=-1,opts,quality=Infinity;
  for(const i of U){
   const good=src.A[i].map((_,k)=>k).filter(k=>restricted.every((a,t)=>a.A[i][k]&R[t]));
   if(!good.length)return;
   let q=good.length;
   if(q>1)q+=0.01*good.reduce((ans,k)=>ans+restricted.filter((a,t)=>(a.A[i][k]&R[t])===R[t]).length,0)/restricted.length;
   if(q<quality){j=i;opts=good;quality=q;if(q===1)break;}
  }
  const V=U.filter(i=>i!==j);
  for(const k of opts){const S=bank.map((a,t)=>R[t]&a.A[j][k]);if(S.some(x=>!x))continue;val[j]=k;go(S,V);val[j]=-1;}
 }
 go(full,orders);return {m,n,calls,first,banks:bank.length,initial:bank.slice(0,8).map(x=>[x.p,x.upper])};
}

const results=[32,14444,83506,164224,0];
for(let m=2;m<=6;m++)if(solve(m).n!==results[m-2])throw Error("wrong count at "+m);
const enc=bankByDepth(6).map(({p,A,F})=>{
 const w=A.map(a=>Array.from({length:1<<a.length},(_,k)=>a.reduce((f,v,i)=>k>>i&1?f|v:f,0n)));
 const rows=Array.from({length:p},(_,i)=>i).filter(i=>F>>BigInt(i)&1n).map(r=>[r,A.map(a=>a.reduce((s,x,j)=>(x>>BigInt(r)&1n)?s|(1<<j):s,0))]);
 return {p,w,rows,F};
});
const pair=(x,y)=>x.rows.some(([r,row])=>{let f=y.F;for(let j=0;j<row.length&&f;j++)f&=y.w[j][row[j]];return f!==0n;});
const bad=[];
for(let i=0;i<enc.length;i++)for(let j=i+1;j<enc.length;j++)if(!pair(enc[i],enc[j]))bad.push([enc[i].p,enc[j].p]);
if(JSON.stringify(bad)!=="[[199,223]]")throw Error("pair census");
const cert=enc.filter(x=>[199,223].includes(x.p)).map(x=>x.rows.map(([r,choices])=>[r,choices[13],choices[15]]));
if(JSON.stringify(cert)!=="[[[25,1,7],[186,3,4]],[[164,2,1]]]")throw Error("named block certificate");
```
