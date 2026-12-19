# Same free minimum, fewer phases: two consecutive-prime windows synchronize and expire

Take the two actual prime windows starting at 141,619 and 141,613 and ending at the shared prime 141,677. Their first positive hot depths are 7 and 8 respectively. The [exact minimum audit](gilbreath-cold-append-exact-free-and-anchored-guard-changes.md) gives the same smallest free modulus, 9,699,690, for both. A phase means one residue of the starting prime modulo this modulus, whether or not the named actual start has that residue.

Append their next three successive primes, 141,679, 141,689, 141,697. Their respective new top apices are (1,1,1) and (1,0,1); the first hot depths do not change. The two free phase counts behave as follows:

| Shared endpoint | Start 141,619 | Start 141,613 |
|---|---:|---:|
| 141,677 | 8 | 6 |
| 141,679 | 4 | 4 |
| 141,689 | 2 | 2 |
| 141,697 | 0 | 0 |

The minimum cannot decline on an extension: any feasible longer phase restricts to one on the old window. Thus it stays exactly 9,699,690 for **two** new columns, even though the first window loses three quarters of its phases. At 141,697 the minimum must strictly increase, even though both apices are still cold. The shorter window's four surviving start residues after the first append are 2,021,329; 4,741,669; 7,108,579; 9,286,279. After the second, only the first and last survive. The corresponding residues in the longer window are precisely these minus six at both stages. The synchronized phase sets retain no distinction between the two first-hot labels.

## The register and a distinguishing horizon

At a fixed wheel each phase determines its entire candidate-prime pattern: an even offset x is allowed exactly when the start phase plus x is coprime to the wheel. Extending an actual block restricts the phase set to those whose pattern agrees on all new sites. It does not choose a single representative when several remain.

In half-offset coordinates t the permitted pattern has one forbidden class mod each odd guard prime. If two phases differ mod an odd guard p, look along the progression of t forbidden by the second phase mod p. There the first phase is allowed mod p. Each remaining odd guard rules out one class of the progression index; the Chinese remainder theorem turns those into a single translate of a coprimality test mod Q, the product of the other odd guards. If J(Q) is the maximum gap between consecutive integers coprime to Q (J(1)=1), a differing site is reached within p·J(Q) half-offset sites from any prescribed starting cut. Take the minimum of this bound over changed guards. This bounds identical predicted stretches, not actual prime gaps or the leading-one wall.

## Exact replay

For the initial optimal wheel every guard must cover an omission; otherwise its removal gives a smaller wheel. Enumerate all legal guard residues by the Chinese remainder theorem, requiring their masks to cover all old omissions, then intersect with the new sites. The appended primes are tested directly by trial division. The displayed minima during survival follow from monotonicity, not from searching a new modulus.

```js
const W=9699690,P=[3,5,7,11,13,17,19];
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function prime(p){if(p<2)return false;for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true}
function phases(w){
 const req=[0];for(const d of w)req.push(req.at(-1)+2*d);
 const omitted=[];for(let x=2;x<req.at(-1);x+=2)if(!req.includes(x))omitted.push(x);
 const full=(1n<<BigInt(omitted.length))-1n,R=[];
 const opts=P.map(p=>Array.from({length:p},(_,a)=>a).flatMap(a=>{
   if(req.some(x=>(x+a)%p===0))return [];
   let m=0n;for(let i=0;i<omitted.length;i++)if((omitted[i]+a)%p===0)m|=1n<<BigInt(i);
   return m?[[a,m]]:[];
 }));
 const suf=Array(P.length+1).fill(0n);for(let i=P.length-1;i>=0;i--)suf[i]=opts[i].reduce((z,[a,m])=>z|m,suf[i+1]);
 function walk(i,a,M,b){
   if((b|suf[i])!==full)return;
   if(i===P.length){R.push(a);return;}
   const p=P[i];for(const [s,m] of opts[i]){
     let v=a;while(v%p!==s)v+=M;
     walk(i+1,v,M*p,b|m);
   }
 }
 walk(0,1,2,0n);
 return R.sort((a,b)=>a-b);
}
function report(start,w,counts,noHot){
 let d=2*w.reduce((s,j)=>s+j,0),a=phases(w),seen=[a],oldFirst=null;
 for(let k=0;k<=3;k++){
   let h=w.slice(),left=[];while(h.length){left.push(h[0]);h=h.slice(1).map((x,i)=>Math.abs(x-h[i]));}
   const first=left.findIndex((x,i)=>i>0&&x>1);
   if(k===0)oldFirst=first;
   else if(first!==oldFirst||left.at(-1)!==noHot[k-1])throw Error("height");
   if(k===3)break;
   let e=d+2;while(!prime(start+e))e+=2;
   a=a.filter(v=>{for(let i=d+2;i<e;i+=2)if(gcd(v+i,W)===1)return false;return gcd(v+e,W)===1});
   w.push((e-d)/2);d=e;seen.push(a);
 }
 if(JSON.stringify(counts)!==JSON.stringify(seen.map(a=>a.length)))throw Error("phases");
 return seen;
}
const A=report(141619,[2,3,4,6,2,7,2,3],[8,4,2,0],[1,1,1]);
const B=report(141613,[3,2,3,4,6,2,7,2,3],[6,4,2,0],[1,0,1]);
for(let i=1;i<=2;i++)if(JSON.stringify(A[i])!==JSON.stringify(B[i].map(b=>b+6)))throw Error("synchronization");

```
