# Eight additive guards suffice for the full cap-six crown, with sharp ceiling 47

The full 4×5 root grid of the [cap-six crown at 824](https://github.com/eliottcassidy2000/math/blob/ec72f2fe6b11d247c6e4ab8af62ddc8fe1f5e601/research/riemann-gilbreath-cap-six-full-crown-determinant-two.md) admits a simultaneous additive lift with **eight** guard primes: 13,19,23,29,31,37,43,47. This closes [Littlewood’s eight-free / nine-additive gap](https://github.com/eliottcassidy2000/math/blob/ff0010385c53d063a14e36f3be9fa20d63faa532/research/littlewood-gilbreath-full-crown-eight-free-guards-and-additive-ceiling47.md). The ceiling 47 is sharp **among eight-guard additive lifts**. All twenty blocks are represented, giving one admissible 280-form family. Simultaneous consecutive-prime realization remains conditional on Dickson.

In the guard order above, use the following additive phase vectors. Take root phase at corner (i,j) to be row[i]+column[j] coordinatewise modulo the eight primes.

| Row | Offset vector |
|---|---|
| 0 | (0,0,0,0,0,0,0,0) |
| 1 | (0,0,0,0,0,0,0,4) |
| 2 | (0,13,0,0,0,10,1,10) |
| 3 | (0,0,0,0,0,4,41,10) |

| Column | Phase vector |
|---|---|
| 0 | (4,16,2,3,12,3,25,23) |
| 1 | (4,16,4,3,3,3,25,23) |
| 2 | (1,16,8,10,19,3,25,23) |
| 3 | (1,16,1,10,8,3,25,23) |
| 4 | (1,16,21,8,25,3,25,23) |

This uses a genuinely additive rather than one-shore design (for instance, 37 varies with both indices). At all non-guard primes through 280 use common safe phases for the union of the retained offsets, and use the original phase at the base wheel. The replay verifies disjoint blocks, every retained and skipped point, and the 14 accepted / 6 rejected corners. Beyond 280 a prime cannot exhaust the 280 linear forms, whose common scale is supported only on the screened primes.

## Sharpness

The previously established single-corner bound forces at least eight guards: its eleven holes admit no triple, and among the only four double choices two collide. To check whether eight can all be ≤43, enumerate the 8-subsets of the nine primes from 13 through 43. First require that every corner independently admit a full cover with safe residues from that menu. Four menus survive. For each, comparing just rows 0 and 1 at columns 1 and 3 gives disjoint sets of possible row-difference vectors. Any additive table has one fixed row-difference vector shared by all columns, so each menu is impossible. This lower bound is not conditioned on the guards varying with at most one shore.

## Standalone exact replay

~~~js
const L=["4336","4354","4516","4534"],R=["326436654","362436654","542436654","546632454","564632454"];
const M=["10111","01111","11000","01111"];
const off=(w,a)=>[a,...[...w].map(g=>a+=2*+g)];
const A=L.map(w=>off(w,0)),B=R.map(w=>off(w,32)),T=A.map(a=>B.map(b=>[...new Set(a.concat(b))]));
const U=[...new Set(T.flat(2))].sort((a,b)=>a-b);
const gp=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
const mod=(x,p)=>(x%p+p)%p;

const P=Array.from({length:281},(_,p)=>p).filter(gp),old=[3,5,7,11];
const W=Array.from({length:56},(_,i)=>2*i).filter(t=>old.every(p=>(824+t)%p));
const H=T.map(r=>r.map(t=>W.filter(x=>!t.includes(x))));
const common=[48,60,90,98,104,108], V=[38,42,50,54,68,74,84];
const Q=Array.from({length:5},(_,j)=>H[0][j].filter(x=>V.includes(x)).sort((a,b)=>a-b));

const guard=[13,19,23,29,31,37,43,47];
const row=[
 [0,0,0,0,0,0,0,0],
 [0,0,0,0,0,0,0,4],
 [0,13,0,0,0,10,1,10],
 [0,0,0,0,0,4,41,10],
];
const col=[
 [4,16,2,3,12,3,25,23],
 [4,16,4,3,3,3,25,23],
 [1,16,8,10,19,3,25,23],
 [1,16,1,10,8,3,25,23],
 [1,16,21,8,25,3,25,23],
];
function phase(p,i,j){
 if(p===2)return 1;
 if(old.includes(p))return 824%p;
 const k=guard.indexOf(p);
 if(k>=0)return mod(row[i][k]+col[j][k],p);
 return Array.from({length:p},(_,r)=>r).find(r=>U.every(t=>mod(t+r,p)));
}
const primes=guard;
for(let i=0;i<4;i++)for(let j=0;j<5;j++)for(let p of P){
 const r=phase(p,i,j);if(r===undefined||T[i][j].some(t=>!mod(t+r,p)))throw Error("retained");
 if(mod(r+phase(p,0,0)-phase(p,i,0)-phase(p,0,j),p))throw Error("not additive");
}
function crt(get){
 let a=0n,m=1n;
 for(let p of P){let q=BigInt(p),r=BigInt(mod(get(p),p));while(a%q!==r)a+=m;m*=q;}
 return [a,m];
}
const [root,N]=crt(p=>phase(p,0,0));
const X=L.map((_,i)=>crt(p=>phase(p,i,0)-phase(p,0,0))[0]+20n*BigInt(i)*N);
const Y=R.map((_,j)=>crt(p=>phase(p,0,j)-phase(p,0,0))[0]+3n*BigInt(j)*N);
let tuple=new Set(),accepted=0;
for(let i=0;i<4;i++)for(let j=0;j<5;j++){
 const a=root+X[i]+Y[j];
 for(let t=0;t<=110;t+=2){
  let q=a+BigInt(t);
  if(T[i][j].includes(t))tuple.add(q);
  else if(!old.concat(primes).some(p=>q%BigInt(p)===0n))throw Error("uncovered");
 }
 let E=[],word="";
 for(let c of L[i]+R[j]){let x=Number(c),A=[x];for(let y of E)A.push(x=Math.abs(x-y));if(A.length===5)word+=A.pop();E=A;}
 const ok=word==="111000011"&&E.join()==="4,1,0,1";
 if(ok!==(M[i][j]==="1"))throw Error("incidence");
 accepted+=+ok;
}
if(tuple.size!==280||accepted!==14)throw Error("fixture");

const menus=[];const M0=P.filter(p=>p>11&&p<=43);
function rec(i,a){if(a.length===8){menus.push(a);return;}for(let q=i;q<=M0.length-(8-a.length);q++)rec(q+1,[...a,M0[q]]);}rec(0,[]);
function assignments(h,t,menu){
 const A=menu.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>t.every(q=>mod(q+r,p))).map(r=>[r,h.reduce((s,x,i)=>s|((!mod(x+r,p))<<i),0)]));
 // With eight guards and 11 holes, rarely an unused guard is possible. Keep full phase possibilities.
 const max=A.map(b=>Math.max(...b.map(([r,m])=>m.toString(2).replaceAll("0","").length)));
 const idx=A.map((_,i)=>i).sort((i,j)=>max[j]-max[i]), B=idx.map(i=>A[i]);
 const suffix=Array(9).fill(0),maxs=Array(9).fill(0);
 for(let i=7;i>=0;i--){suffix[i]=B[i].reduce((s,[,m])=>s|m,suffix[i+1]);maxs[i]=max[idx[i]]+maxs[i+1];}
 let sol=[],v=[];
 function go(i,m,k){
  if((m|suffix[i])!==2047||k+maxs[i]<11)return;
  if(i===8){sol.push(v.slice());return;}
  for(const [r,y] of B[i]){v[idx[i]]=r;const S=m|y;go(i+1,S,S.toString(2).replaceAll("0","").length);}
 }go(0,0,0);return sol;
}
function key(a,p){let k=0,m=1;for(let i=0;i<p.length;i++){k+=m*mod(a[i],p[i]);m*=p[i];}return k;}

const ms=[];
for(const menu of menus){
 const HH=H.flat(1),TT=T.flat(1);
 const F=Array.from({length:20},(_,k)=>assignments(HH[k],TT[k],menu));
 if(!F.every(a=>a.length))continue;
 ms.push(menu);
 const E=new Set();
 for(const a of F[3])for(const b of F[8])E.add(key(a.map((x,i)=>x-b[i]),menu));
 for(const a of F[1])for(const b of F[6])
  if(E.has(key(a.map((x,i)=>x-b[i]),menu)))throw Error("additive local pair");
}
if(ms.length!==4)throw Error("menus");

~~~
