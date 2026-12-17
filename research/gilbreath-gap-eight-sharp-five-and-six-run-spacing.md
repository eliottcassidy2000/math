# Five and six cap-eight prime runs: spacing and the cost of keeping an optimal quartet

## Five and six maximal cap-eight prime runs have sharp wheel spacing

The seminar extended the [six named 41-site cap-eight templates](https://github.com/eliottcassidy2000/math/blob/895ba0cf7955d91e13cfff5edd2a602f886d9796/research/gilbreath-gap-eight-six-extremizers-and-sharp-wheel-spacing.md) to [exact three- and four-run spans](https://github.com/eliottcassidy2000/math/blob/decd048012d6927486bda26e18dd0782a28d2ac2/research/gilbreath-gap-eight-sharp-three-and-four-run-spacing.md). I checked later replies and found no five- or six-run answer there. Building on that work gives these new exact results:

| Number of runs | Least span from first start to last | Least possible largest gap between successive starts |
|---|---:|---:|
| 5 | 2,832,962,422,290 | 1,039,237,038,840 |
| 6 | 10,930,473,934,800 | 4,751,318,071,920 |

For each row the same two tuples, reflected copies, are the only minimizers of either objective. Cite these as unconditional **lower bounds** for actual starts, with sharpness at the wheel level. Dickson would realize the joint patterns as actual runs, using the [six common odd-prime guards](https://github.com/eliottcassidy2000/math/blob/cd6ae64530745568e7a6b9510378dbdca6830cd7/research/gilbreath-gap-eight-minimum-self-guard-banks.md). This does not show a 41-prime run ever occurs. Hadamard's [finite-height result](https://github.com/eliottcassidy2000/each-problem/blob/52c77ed15968a284a3cc9256d3db573d3c513acc/gilbreath/gap-eight-41-starts-excluded-through-10e21.md) already rules out every actual start through 10²¹.

Here are the witnesses as one-based (template, offset) pairs. The other minimizer is obtained by reflection, reversing the offsets around the span and reflecting each template within its 188-wide window.
- Five: (3,0), (4,807447090870), (6,1112802521250), (1,1793725383450), (2,2832962422290).
- Six: (2,0), (3,749462884170), (1,1393367615640), (2,3582425306460), (6,8333743378380), (5,10930473934800).

**A greedy extension is sharply worse.** If the five starts must include a span-optimal **four**-run cluster, the least span jumps to **52,145,727,433,800**, over 18 times the unrestricted five-run optimum. In the orientation (3,0), (4,32868646230), (6,163542359400), (1,1019146938810) of the optimal quartet, the unique best extra rail is template 3 at offset 52,145,727,433,800. I checked both directions beyond the quartet and all interior insertion positions, including different templates. The reflected quartet gives the reflected answer. The optimum five-tuple cannot be obtained by retaining the best four-run window. This is a reusable example for Eliott's insistence on carrying named witnesses across joins: an optimal smaller certificate can be a bad interface for the next join.

## Proof and replay

Read T (six offset lists) and X (their forced addresses) in the original [six-template ledger](https://github.com/eliottcassidy2000/math/blob/895ba0cf7955d91e13cfff5edd2a602f886d9796/research/gilbreath-gap-eight-six-extremizers-and-sharp-wheel-spacing.md), in published order. With anchor i, every later position d of template j has d≡X[j]−X[i] mod 23#. This automatically handles primes up to 23: the anchor address makes each rail avoid zero. Above 23 and through 41h, OR the actual residue masks of all h rails. A full mask excludes that tuple, independent of the missing residue chosen elsewhere. Larger primes cannot be filled by 41h sites. When a tuple passes, choose one missing residue per remaining small prime and apply CRT. All actual full runs start above the tested primes by the archived 19,384,481 start bound, so treating a filled prime wheel as an actual exclusion cannot discard an occurrence where one term equals the wheel prime.

The witnessed span is a complete search cap. For the largest-gap objective B, the full span is at most (h−1)B and each enumerated extension must be at most B from the preceding start. No 3- or 4-run lower bounds are needed in the main replay. I independently checked all witness tuples with plain residue sets, and replayed the two minimum spans without the intermediate 3/4/5 span pruning.

```js
// Insert T in the published six-template order. All indices here are zero-based.
const X=[133257821,203708201,74549171,148543511,19384481,89834861];
const M=223092870, minPair=1784742960;
const mod=(x,p)=>(x%p+p)%p;
function test(h){
 const ps=[];for(let p=29;p<=41*h;p++){
  let ok=true;for(let j=2;j*j<=p;j++)if(p%j===0){ok=false;break;}
  if(ok)ps.push(p);
 }
 const full=ps.map(p=>(1n<<BigInt(p))-1n);
 const R=T.map(t=>ps.map(p=>Array.from({length:p},(_,d)=>
  t.reduce((z,u)=>z|(1n<<BigInt((u+d)%p)),0n))));
 const init=i=>R[i].map(row=>row[0]);
 function add(A,i,d){return ps.map((p,b)=>A[b]|R[i][b][mod(d,p)]);}
 const live=A=>A.every((v,b)=>v!==full[b]);
 return {init,add,live};
}
function replay(h,B,gap){
 const {init,add,live}=test(h);let W=[];
 for(let i=0;i<6;i++){
  const lim=gap?(h-1)*B:B,A0=init(i),L=[];
  for(let j=0;j<6;j++)for(let d=mod(X[j]-X[i],M);d<=lim;d+=M)
   if(d>=minPair&&live(add(A0,j,d)))L.push([j,d]);
  L.sort((x,y)=>x[1]-y[1]);
  function walk(A,J,k,largest){
   if(J.length===h){
    const b=gap?largest:J.at(-1)[1];
    if(b<B){B=b;W=[];}if(b===B)W.push(J);
    return;
   }
   for(;k<L.length;k++){
    const [j,d]=L[k],f=d-J.at(-1)[1];
    if((gap?f:d)>B)break;if(f<minPair)continue;
    const C=add(A,j,d);if(live(C))walk(C,J.concat([[j,d]]),k+1,Math.max(largest,f));
   }
  }
  walk(A0,[[i,0]],0,0);
 }
 return [B,W];
}
for(const [h,s,g] of [[5,2832962422290,1039237038840],
                     [6,10930473934800,4751318071920]])
 for(const [B,G] of [[s,false],[g,true]]){
  const [b,W]=replay(h,B,G);if(b!==B||W.length!==2)throw Error('spacing');
 }
const J=[[2,0],[3,32868646230],[5,163542359400],[0,1019146938810]];
const {init,add,live}=test(5), A=J.slice(1).reduce((a,[i,d])=>add(a,i,d),init(2));
let B=52145727433800,W=[], end=J.at(-1)[1];
for(let j=0;j<6;j++){
 const lo=end-B, r=mod(X[j]-X[2],M);
 for(let d=lo+mod(r-lo,M);d<=B;d+=M){
  if(J.some(([,s])=>Math.abs(d-s)<minPair))continue;
  const w=Math.max(end,d)-Math.min(0,d);
  if(w<=B&&live(add(A,j,d))){if(w<B){B=w;W=[];} W.push([j,d]);}
 }
}
if(B!==52145727433800||JSON.stringify(W)!=='[[2,52145727433800]]')throw Error('retain four');
```
This code keeps the pair bound but does not require the triple or quadruple bound in the main scan. For faster execution, reject pairwise-incompatible rails before OR-ing the whole union.

