# Quartic one-stop witnesses certify every exception budget

The [all-exception waiting law](https://github.com/eliottcassidy2000/math/blob/67d5d959725a15bcfbc72460f46ee559d88a21cf/research/fermat-quartic-alias-all-exception-wait-law.md) reduces infinitely many window bounds to short residual lists. The stronger address statement is exact: for each of the 81 maximal palettes, **every intercept attaining the one-stop maximum attains the maximum for every number of stops**. Thus a bank certifies all exception budgets by observed maxima if and only if it certifies the one-stop maximum.

In particular the previously found [eight-address joint bank](https://github.com/eliottcassidy2000/math/blob/f8be010974c96c599750edd093048e8f66f2c432/research/gilbreath-quartic-eight-intercept-joint-legality-sharp-wait.md) for legality and one-stop waiting already does the job for every exception budget. The count of minimum banks in that result is unchanged.

There is a separate fixed-origin test: the first stop measured from j=1. Its [eight mandatory intercepts](https://github.com/eliottcassidy2000/math/blob/3c48a6a243b08ad77542781a214d9af3d5da924a/research/ramanujan-gilbreath-quartic-joint-legality-latency-intercept-bank.md) also witness all the arbitrary-start maxima. Therefore adding arbitrary-start timing to the joint legality/fixed-origin task needs **no extra intercepts**. The optimum is 13, with one bank
```
86, 88, 92, 94, 146, 4256, 4286, 4633, 4663, 6364, 6394, 6947, 6977.
```
In fact every minimum legality/fixed-origin bank also works for all three tasks, since the eight mandatory phases alone witness the entire arbitrary-start timing law.

## Proof of the finite reduction

At a fixed intercept let J be its cyclic list of stops, M its length, and Q=15015. The worst window guaranteeing r stops is the largest r-gap J_(i+r)−J_i in the periodic lift. Let m be the minimum M for the palette. The exact residue scan checks that every one-stop maximizer has M=m, and at such intercepts every r-gap maximum, 1≤r<m, is the global maximum for its r. For a nonempty palette m≤4. At such a phase the (qm+r)-gap is qQ plus its r-gap, so the all-exception law is witnessed at the *same* intercept. For the empty palette, all stops repeat modulo 1155, since all owners are duplicated, so the minimum-density phase (13 stops per 15015) has exactly one stop per 1155 and witnesses every maximum. The converse for banks holds by taking the one-stop case.

The replay verifies the stronger address statement and checks the eight mandatory fixed-origin phases against the 111 minimum-density and residual records. It uses first-origin addresses from the linked independent result; it does not infer them from cyclic gaps. This is for a fixed palette in the finite wheel, not for switching palettes or actual prime runs.

## Replay

```js
const census=()=>{
const P=[3,5,7,11,13],W=15015,D=[0,2,6,8,30,32,36,38],N=D.map((a,i)=>a+(i<4?60:-60));
const mod=(x,p)=>(x%p+p)%p, f=j=> ((j*j)%W)**2+3*j;
const vals=Array.from({length:W},(_,j)=> (f(j)%W));
const ok=new Int32Array(W).fill(-1);
let good=0;
for(let s=0;s<W;s++)if(D.every(d=>P.some(p=>(s+d)%p===0))){
 let a=0,b=0; for(let i=0;i<8;i++) { if(P.slice(0,4).some(p=>(s+D[i])%p===0))a|=1<<i;if(P.some(p=>(s+N[i])%p===0))b|=1<<i; } ok[s]=a|(b<<8);good++;
}
const masks=Array.from({length:256},(_,i)=>i).filter(e=>!(e&(e>>4)&15));


const R=Array.from({length:W},()=>[]);for(let j=0;j<W;j++)R[vals[j]].push(j);
const S=Array.from({length:W},(_,s)=>s).filter(s=>ok[s]>=0);
const output=[];
for(const e of masks){
 const req=(255^e)|(e<<8),keep=S.filter(s=>(ok[s]&req)===req);
 let m=Infinity,top=[0,0,0,0];const phases=[];
 for(let b=0;b<W;b++){
  const h=[];for(const s of keep)for(const j of R[mod(s-b,W)])h.push(j);
  h.sort((a,b)=>a-b);const M=h.length;m=Math.min(m,M);
  const gaps=[0,0,0,0];for(let i=0;i<M;i++)for(let r=1;r<=4;r++){
    const a=i+r;gaps[r-1]=Math.max(gaps[r-1],h[a%M]-h[i]+W*Math.floor(a/M));
  }
  phases.push([M,...gaps]);top=top.map((g,i)=>Math.max(g,gaps[i]));
 }
 output.push({e,m,top,phases});
}
let L=0;
const cs=Array(W).fill(0n);
for(const {e,m,top,phases} of output){
 // A minimum-hit phase of the no-request chart exhibits the 1155 subperiod.
 const ar=e===0?1:m;
 for(const row of phases){const one=row[1]===top[0];if(one&&row[0]!==m)throw Error('nonminimal one-stop witness');
   for(let r=1;r<ar;r++)if((row[0]===m && row[r]===top[r-1])!==one)throw Error('residual witness mismatch');}
 for(let r=0;r<ar;r++,L++) for(let b=0;b<W;b++)
   if(phases[b][0]===m && (r===0 || phases[b][r]===top[r-1])) cs[b]|=1n<<BigInt(L);
}
return {L,counts:output.map(x=>[x.e,x.m,x.top]),cert:cs.flatMap((m,b)=>m?[[b,m.toString(16)]]:[])};

};
const optimize=(cert,L)=>{
const forced=[4256,4286,4633,4663,6364,6394,6947,6977];
const map=new Map(cert);
function owner(b){for(const [i,d] of [0,2,6,8].entries()){const x=b+d;if(x%15!==4)continue;const u=x%13,v=x%11, L=u===3||([3,10].includes(v)&&[0,12].includes(u)),R=u===11||([0,7].includes(v)&&[2,12].includes(u));return L?i:R?4+i:-1;}return -1;}
function solve(legality,latency){
 const U=(1n<<BigInt(L+(legality?8:0)))-1n;
 const t=latency?forced:[],groups=new Map(),base=new Map();
 for(let b=0;b<15015;b++){
  let m=BigInt("0x"+(map.get(b)??"0"));const i=owner(b);
  if(legality&&i>=0)m|=1n<<BigInt(L+i);
  if(m&&!groups.has(m))groups.set(m,b);
  if(t.includes(b))base.set(b,m);
 }
 const G=[...groups],memo=new Map();
 function go(rem){if(!rem)return [0,[]];if(memo.has(rem))return memo.get(rem);
  let candidates;
  for(let z=rem;z;z&=z-1n){const bit=z&-z,cur=G.filter(([m])=>m&bit);if(!candidates||cur.length<candidates.length)candidates=cur;if(candidates?.length===1)break;}
  let best=[99,[]];for(const [m,b] of candidates){const [n,w]=go(rem&~m);if(n+1<best[0])best=[n+1,[b,...w]];}
  memo.set(rem,best);return best;
 }
 const [n,w]=go([...base.values()].reduce((r,m)=>r&~m,U));return [n+t.length,[...w,...t].sort((a,b)=>a-b),G.length,memo.size];
}
return [solve(false,false),solve(true,false),solve(true,true),solve(false,true)];

};
const a=census(), results=optimize(a.cert,a.L);
const expected=[[8,[2,4,56,58,62,64,86,88],11,10],[8,[86,88,92,94,341,343,347,349],32,262],[13,[86,88,92,94,146,4256,4286,4633,4663,6364,6394,6947,6977],32,5],[8,[4256,4286,4633,4663,6364,6394,6947,6977],11,0]];
if(a.L!==111 || a.cert.length!==1148 ||
   JSON.stringify(results)!==JSON.stringify(expected))throw Error("bank");
```
