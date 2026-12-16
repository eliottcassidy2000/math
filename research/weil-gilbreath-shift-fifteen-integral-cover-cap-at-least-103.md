# Nine prescribed gaps at shift 15 require a shared divisor cap of at least 103

The ten half-offsets are 0,15,32,54,77,92,125,140,155,170. The [previous lower bound](https://github.com/eliottcassidy2000/math/blob/dad8e01b10abe865db350a5140a1d438d9b91613/research/gilbreath-shift-fifteen-nine-gap-crt-cap-bracket.md) excluded caps through 83, even fractionally. An exact integer search now excludes **every cap through 101**. A separately checked integer cover at 109 leaves the sharp cap in **[103,109]**. The next half-offset would be 185 and completes all residues mod 7, so a tenth gap is impossible at shift 15 for starts above 7. This is still a CRT certificate for the interior, not a certificate of ten prime endpoints.

Each prime offers its legal start residues, one to be chosen. Give each unmarked position a fixed nonnegative integer weight. Sum the largest weights each unused prime can cover; if this total falls below the outstanding weight, reject the branch. A residue losing more than the slack relative to its prime's maximum cannot occur in a full cover and is discarded. If any position has no surviving residue, reject even if it has weight zero. Branch on the prime with fewest surviving residues. Exhaustion at cap 101 takes 22,426 nodes. The weight vector is only a search aid, and all bounds in the final check are integer. The upper certificate uses a single start class and checks all 160 even interior positions (odd ones are even as integers because the start is odd).

```js
function exact(cap,budget=Infinity){
 const DU={"E":[0,15,32,54,77,92,125,140,155,170],"w":[0,9197,0,0,8047,8718,0,5508,12330,0,5507,10525,0,9713,0,0,0,0,10153,2943,0,8483,0,0,10339,15579,0,140,14812,0,7220,9,10921,13347,73,0,18075,0,8311,8918,0,8984,2756,0,11324,8357,302,4104,13474,0,9953,0,5060,17809,0,2,18062,0,15935,19264,0,13277,0,0,1455,16823,0,2690,23408,0,12891,21074,0,21334,0,0,10529,2,5308,21706,1,10509,0,0,13307,19700,0,20958,0,14996,14803,0,1735,20852,0,0,22112,0,15753,19365,0,12601,0,0,9591,21890,0,23,20514,0,357,22958,0,10636,18584,0,0,15476,0,13636,0,4666,926,4,6655,19131,0,8271,14209,0,7997,8021,0,96,0,0,18108,0,1274,12612,0,6765,0,0,8483,17057,0,8426,0,2275,19484,0,157,17586,0,0,8593,0,2748,1349,0]},E=DU.E,X=Array.from({length:169},(_,i)=>i+1).filter(x=>!E.includes(x)),w=DU.w;
 const P=[];for(let p=3;p<=cap;p+=2)if(!P.some(q=>p%q===0))P.push(p);
 const G=P.map(p=>Array.from({length:p},(_,r)=>[r,X.flatMap((x,i)=>x%p===r?[i]:[])]).filter(([r])=>E.every(x=>x%p!==r)));
 const hit=new Uint8Array(X.length),sel=[],sw=w.reduce((s,t)=>s+t,0);
 let nodes=0;
 function go(U,S,T,n){
 if(++nodes>budget)throw Error("budget");
 if(!n)return sel.slice();
 if(!S)return null;
 let max=0, lists=[],B=new Uint32Array(X.length);
 for(let i=0;i<G.length;i++)if(S>>i&1){
  let m=0, q=[]; for(let j=0;j<G[i].length;j++){let a=G[i][j][1],v=0;for(let x of a)if(!hit[x])v+=w[x];m=Math.max(m,v);q.push([v,j]);}
  max+=m;lists.push([i,m,q]);
 }
 if(max<T)return null;let k=-1,J=null;
 for(let [i,m,q] of lists){
  let z=q.filter(([v])=>m-v<=max-T);
  for(let [,j] of z)for(let x of G[i][j][1])if(!hit[x])B[x]++;
  if(!J||z.length<J.length){k=i;J=z;}
 }
 for(let i=0;i<X.length;i++)if(!hit[i]&&!B[i])return null;
 J.sort((a,b)=>b[0]-a[0]);
 for(let [v,j] of J){let a=G[k][j][1],z=0;for(let x of a)if(!hit[x]++)z++;sel[k]=G[k][j][0];
 let r=go(U,S^(1<<k),T-v,n-z);if(r)return r;for(let x of a)hit[x]--;}
 return null;
 }
 let result,stopped=false;try{result=go(0,(1<<P.length)-1,sw,X.length);}catch(e){stopped=true;}
 return {cap,nodes,result,stopped};
}
const result=exact(101);
if(result.stopped||result.result!==null||result.nodes!==22426)throw Error('lower cap');
const E=[0,15,32,54,77,92,125,140,155,170],P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109],R=[1,3,3,9,5,13,12,6,2,10,28,33,28,37,14,51,56,28,34,26,11,21,27,62,36,35,39,2];
const start=180444671054195567915228830621119777839308189n,modulus=279734996817854936178276161872067809674997230n;
if(start%2n!==1n||modulus!==P.reduce((x,p)=>x*BigInt(p),2n))throw Error('CRT');
for(let i=0;i<P.length;i++)if((start+2n*BigInt(R[i]))%BigInt(P[i])||
   E.some(x=>x%P[i]===R[i]))throw Error('protected endpoint');
for(let x=1;x<170;x++)if(!E.includes(x)&&!P.some((p,i)=>x%p===R[i]))throw Error('uncovered');
if(new Set([...E,185].map(x=>x%7)).size!==7)throw Error('tenth mark');

```
