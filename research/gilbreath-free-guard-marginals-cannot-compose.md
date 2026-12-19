# Single-prime phase summaries cannot predict two cold extensions

The [phase census](https://github.com/eliottcassidy2000/math/blob/52f6ee09547f9fd268ebf105c8cfed2019cf11e4/research/gilbreath-free-wheel-phase-attrition-of-two-actual-extensions.md) gives eight valid residues for the minimum free wheel 9,699,690 through the consecutive-prime block from 141,619 to 141,677. Its next two primes are 141,679 and 141,689. Both appends are cold and the first-hit depth stays at seven.

Take two unweighted sub-pools of the eight certified phases:

- X={5,102,029; 9,286,279}
- Y={4,741,669; 9,646,639}

For each prime dividing the wheel, the two pools have **identical residue histograms**, including multiplicities. After the first append both pools have exactly one phase left. After the second, X still has one and Y has none. Thus one-time summaries at each prime cannot compose to predict the second extension at this fixed optimum. These are sub-pools of phases for a fixed actual block, not two independent blocks or two new patterns asserted to occur on primes.

## Exactly which join is missing

In the full eight-phase pool the first append is equivalent to requiring residue 12 modulo 17. The second append, among those survivors, is equivalent to requiring residue 2 modulo 11. The events at lengths one and two are therefore the named first condition and the named joint condition. This is not an assertion that the second appended prime alone gives the restriction mod 11 for all possible phases: the second append also includes four intervening odd omissions.

The initial 17×11 joint histogram suffices for both survival counts under arbitrary phase weights on this support. Separate marginals cannot suffice, by X and Y. The two pools are the opposite diagonals of a rectangle on the coupled coordinate groups (11,13) and (17,19), with all other coordinates constant. In the full eight-state pool the Cartesian product of single-prime residue supports contains 81 tuples, but enforcing the observed support of every pair leaves exactly the original eight. At the next stage the analogous figures are 18 and four. Thus the pair support recovers membership here although single-prime supports and their multiplicities lose predictive information.

The certificate requires two phases per pool, and this size is sharp for a genuine marginal trade at a fixed squarefree wheel: a singleton's complete list of residue reports uniquely determines it by the Chinese remainder theorem.

## Replay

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

const equal=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
const x=[5102029,9286279],y=[4741669,9646639];
if(![...x,...y].every(r=>A[0].includes(r)))throw Error("unsupported phase");
for(const p of P)if(!equal(x.map(a=>a%p).sort((a,b)=>a-b),y.map(a=>a%p).sort((a,b)=>a-b)))throw Error("marginal");
for(const [v,want] of [[x,[2,1,1,0]],[y,[2,1,0,0]]]){
 if(!equal(A.map(s=>v.filter(r=>s.includes(r)).length),want))throw Error("survival");
}
if(!equal(A[1],A[0].filter(r=>r%17===12))||
   !equal(A[2],A[0].filter(r=>r%17===12&&r%11===2)))throw Error("named pair");
for(let i=0;i<3;i++){
 const S=A[i], domains=P.map(p=>[...new Set(S.map(a=>a%p))]);
 let cart=[[]];for(const d of domains)cart=cart.flatMap(c=>d.map(r=>[...c,r]));
 const pairClosed=cart.filter(c=>P.every((p,j)=>P.every((q,k)=>j>=k||S.some(a=>a%p===c[j]&&a%q===c[k]))));
 if(pairClosed.length!==S.length)throw Error("pair closure");
}
```

Related concept: [missed interaction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md); passing every separate test is not the same as retaining the named conjunction. This finite obstruction does not bound the Gilbreath wall.
