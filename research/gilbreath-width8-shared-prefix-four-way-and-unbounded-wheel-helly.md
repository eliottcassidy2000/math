# Four-way and unbounded-arity wheel obstructions on one width-eight prefix

The [sharp triple-only witness](https://github.com/eliottcassidy2000/math/blob/8bc0c6e9ec947f63053b8b07e41cc4d158167ce3/research/gilbreath-width8-shared-prefix-triple-only-wheel-helly.md) compares alternative third blocks over the same marked first two source letters (1,5). Require positive even filler/scale, unit filler modulo 3, common left mark, and the two local depth-eight first-hit conditions. A *minimal k-way obstruction* at a prime means the prefix union all k alternatives fills the wheel, but deleting any one alternative leaves a hole. The alternatives are not successive blocks.

The least obstruction primes for k=3,4,5,6,7,8 are exactly **11,13,17,19,19,23**. For four ways at prime 13, imposing that every proper subfamily is jointly admissible at **all** primes, the exact least largest gap is **21,280**. The optimum can use four alternating third masks: take C=980, K=350, and third letters **16,31,34,58**. The four omission sets modulo 13, still in one common offset frame, are
```
{2,3,8}, {3,6,8,11}, {2,6,8}, {2,3,6,7,11,12}.
```
Deleting the first, second, third, or fourth alternative leaves exactly 6,2,3,8 respectively. Their quadruple has no common phase. All three optimal letter sets appear in the replay. These are synthetic admissible branches, not any claim about consecutive prime realizability.

## Why no bounded number of local views suffices

Fix any odd prime p>17 and the same width-eight prefix with unit K mod p and C≡K mod 3. The prefix has at most 17 offsets; its missing residues are at least p−17. Allow only **full** third blocks. By choosing t≡2 mod 3 and its residue mod p, their marks C+Kt realize every residue mod p. Take t as large as necessary for the strict next first hit. The union of these alternative traces fills the wheel because the first cell after the seam can realize every residue. Select an inclusion-minimal subfamily that still fills it. Each alternative adds at most eight cells, so this minimal obstruction has at least ceil((p−17)/8) alternatives.

To make all proper subfamilies admissible at every other prime, scale the same C,K and all gaps by the product of primes up to the total number of addresses, omitting 3 and p. This preserves first hits, positivity, evenness and the mod-3 marked phase. It also preserves the p obstruction because it is a unit there. Every other relevant wheel is collapsed by the scale, except 3 which already has a common hole by the mask rule. Thus there is no finite universal number of next blocks whose checked overlaps can guarantee full gluing, even with all future masks full and a common exact first-hit convention.

## Why the finite thresholds are exact

At primes 2 and 3 the agreed mask convention leaves no minimal conflict; at primes 5,7 the two-block argument in the earlier note rules out conflicts of size at least three. For the small odd primes in the table, if K is zero modulo p all alternatives have the same trace, so they cannot form a minimal obstruction of size at least two. Otherwise normalize K=1, allow every C mod p, and compute all distinct omission sets for the common prefix and one third block. The modular letter residue is independent of the full/alternating choice by CRT with mod 3. During the small search, retain the common intersection and every leave-one-out intersection. A minimal obstruction first has zero full intersection with all its leave-one-out intersections nonzero. A proper nonempty subset whose own intersection is zero can be discarded without losing a minimal example.

For p=13 the occurrence of a four-way obstruction *forces* C/K=8 mod 13, by this exact residue census. Hence the middle marked gap F=C+5K is divisible by 13 as well as 210. Also 10|K; K is a unit modulo 3 and 13; F/8<K<F/5; every third mark must exceed 2F. These necessary constraints make the height search finite under the exhibited cap. Each proper triple uses at most 41 distinct physical addresses, so the wheels through 41 suffice. The second replay checks all proper-subfamily wheel intersections and the common 13-wheel obstruction, and proves the optimum without extrapolating from one ratio.

## Exact modular thresholds

```js

function commonBank(p,C){
 const A=(x)=>((x%p)+p)%p,all=(1n<<BigInt(p))-1n;
 let x=0,S=1n;
 for(let i=0;i<16;i++){x=A(x+C+(i<8?(i&1?0:1):5));S|=1n<<BigInt(x);}
 let M=all^S;if(!M)return [];
 const Q=new Map();
 for(let mask=0;mask<2;mask++)for(let t=0;t<p;t++){
  let xx=x,V=S;
  for(let i=0;i<8;i++){xx=A(xx+C+(mask||!(i&1)?t:0));V|=1n<<BigInt(xx);}
  let B=all^V;if(B&&!Q.has(B))Q.set(B,[mask,t,B]);
 }
 return [x,M,[...Q.values()]];
}
function find(p,C,n){
 const bank=commonBank(p,C);if(!bank.length)return null;const [x,M,Q]=bank;
 let s=[];
 function dfs(start,inter,old){
  if(s.length===n)return inter===0n?s.map(j=>Q[j]):null;
  for(let i=start;i<=Q.length-(n-s.length);i++){
   let v=Q[i][2], w=inter&v;if((s.length+1<n&&w===0n)||s.length+1===n&&w!==0n)continue;
   if(old.some(a=>!(a&v)))continue;
   s.push(i);let ans=dfs(i+1,w,old.map(a=>a&v).concat([inter]));if(ans)return ans;s.pop();
  }
  return null;
 }
 let R=dfs(0,M,[]);return R&&[x,M,R];
}

const primes=[5,7,11,13,17,19,23];
const rows=[];
for(let n=3;n<=8;n++){
 let got=null;outer:for(let p of primes)for(let C=0;C<p;C++)if(find(p,C,n)){got=[p,C];break outer;}
 rows.push(got);
}
if(JSON.stringify(rows)!=="[[11,6],[13,8],[17,0],[19,0],[19,0],[23,0]]")throw Error(rows);
if(Array.from({length:13},(_,C)=>C).filter(C=>find(13,C,4)!==null).join()!=="8")throw Error("p13 ratio");
console.log(rows);

```

## Exact physical height at the first four-way prime

```js

const P=[2,3,5,7,11,13,17,19,23,29,31,37,41],b=8,ip=5,dp=13,md=(x,p)=>(x%p+p)%p;
function alternatives(F,K,H){
 let C=F-5*K,Q=[];
 for(let p of P){
  let x=0,M=1n;for(let j=0;j<16;j++){x=md(x+(j<8?(j&1?C:C+K):F),p);M|=1n<<BigInt(x);}
  let all=(1n<<BigInt(p))-1n; if(M===all)return [];
  Q.push([p,x,M,all]);
 }
 const R=[];
 for(let t=6+Math.floor(F/K);F+(t-5)*K<=H;t++)if(t%3){
  let A=F+(t-5)*K;
  const obs=Q.map(([p,x,M,all])=>{for(let j=0;j<8;j++){x=md(x+(t%3===2||!(j&1)?A:C),p);M|=1n<<BigInt(x);}return all^M;});
  if(obs.every(Boolean))R.push([t,A,obs]);
 }
 return R;
}
function search(H){
 let best=H,R=[],J=0;
 for(let F=2730;2*F<best;F+=2730)for(let K=(Math.floor(F/80)+1)*10;5*K<F;K+=10){
  if(K%3===0||K%13===0)continue;
  const A=alternatives(F,K,best);if(A.length<4)continue;
  let I=[];
  function go(i,common,others){
   if(I.length===4){
    J++;let gain=A[I.at(-1)][1];if(gain<best){best=gain;R=[];}
    R.push([F-5*K,K,F,I.map(i=>A[i].slice(0,2)),I.map(i=>String(A[i][2][ip]))]);return;
   }
   for(let j=i;j<=A.length-(4-I.length)&&A[j][1]<=best;j++){
    let M=A[j][2],C=common.map((x,k)=>x&M[k]),L=others.map(y=>y.map((a,k)=>a&M[k]));
    if(L.some(y=>y.some(v=>!v)))continue;
    if(I.length<3&&C.some(v=>!v)||I.length===3&&C[ip])continue;
    I.push(j);go(j+1,C,L.concat([common]));I.pop();
   }
  }
  go(0,P.map(p=>(1n<<BigInt(p))-1n),[]);
 }
 return [best,R,J];
}
const A=search(30000);if(JSON.stringify(A.slice(0,2))!=='[21280,[[980,350,2730,[[16,6580],[29,11130],[31,11830],[58,21280]],["268","324","2376","6348"]],[980,350,2730,[[16,6580],[31,11830],[34,12880],[58,21280]],["268","2376","324","6348"]],[980,350,2730,[[31,11830],[34,12880],[50,18480],[58,21280]],["2376","324","268","6348"]]]]')throw Error(A);console.log(A);

```
