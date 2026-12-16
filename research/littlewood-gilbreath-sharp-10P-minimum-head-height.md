# Smallest integer head height for the 106-mark 10P obstruction

Take six strictly increasing nonnegative integer head values below a constant plateau C, and 106 marks t_j+ju with physical offsets twice those values. The tail forces u to be a multiple of the odd primorial P through 100. The [complete modular table](https://github.com/eliottcassidy2000/math/blob/bd113c2b0412aa74da6132e95cace4a529a6083c/research/gilbreath-six-head-all-zero-deficit-masks.md) gives a sharp bounded multiplier of 10. Here the objective is the smallest integer plateau attaining it.

**Exact: C=10216.** The first five entries in every minimizing head are 0, 2842, 6007, 7051, 8973. The last is 10216−D for D in {103,309,618,721,1030,1236}. In these heads prime 103 rules out multipliers 1–4, prime 101 rules out 5–9, and 10 passes. This is not an assertion of consecutive primes.

## First count the charts, then lift

Neither fringe field can be forced, since 10 is coprime to both. The cited exact table says attaining 10 then requires one zero mod 103 and no zeros mod 101. Their veto capacities are four and five, so they partition the nine rejected trials. Their missing tail labels are (3,4,5) and (5).

Write D_i=C−t_i and a_i=D_i/P modulo a fringe prime. Head slot i fills missing label h at trial k exactly when a_i=k(i−h). These products lie between −45 and 45, so there are no modular coincidences. For each choice of the normalized zero position and the four trials rejected at 103, assign a shared deficit to each tagged slot, covering every trial/hole pair. The exhaustion finds exactly **five** mod-103 normalized charts. The other five trials must be assigned bijectively to slots 0 through 4 modulo 101, while slot 5 may be any nonzero class.

Scale the specified *residues* by P (which is 7 mod 103 and 14 mod 101). Do not scale the integer head. The first five deficits then lie on named progressions mod 10403, and the last on one progression mod 103, excluding multiples of 101. Search the chains 0<D_5<…<D_0≤55480 from the low end, rejecting chains that exhaust mod 3, 5 or 7 with the plateau. Primes larger than 7 through 100 already pass, since there are at most seven residues once u is a multiple of P. The factor 2 handles parity. The comparison cap 55480 includes an independently verified witness below it.

Since t_0 is nonnegative, C≥D_0. Conversely take C=D_0 to obtain an admissible nonnegative head. The replay exhausts all deficits at or below the best bound and checks each multiplier from 1 through 10 by literal residue coverage.

```js
const patterns=(()=>{
const M=10403, P=103,Q=101;
const mod=(x,m)=>(x%m+m)%m;
const patterns=[];
function derive(Z,ks){
 const H=[3,4,5].filter(j=>j!==Z), G=ks.flatMap(k=>H.map(h=>[k,h]));
 const T=Array(6).fill(null);T[Z]=0;const S=new Map;
 function go(){let options=null;
  for(const [k,h] of G){
   if(T.some((x,i)=>x!==null&&x===k*(i-h)))continue;
   const A=T.flatMap((x,i)=>x===null&&i!==h?[[i,k*(i-h)]]:[]);
   if(!A.length)return;if(options===null||A.length<options.length)options=A;
  }
  if(options===null){S.set(JSON.stringify(T),T.slice());return}
  for(const [i,x] of options){T[i]=x;go();T[i]=null}
 }
 go();return [...S.values()]
}
for(let Z=0;Z<6;Z++)for(let mask=0;mask<512;mask++){
 const ks=Array.from({length:9},(_,i)=>i+1).filter(k=>mask>>(k-1)&1);
 if(ks.length!==4)continue;
 const ps=derive(Z,ks);
 if(ps.length)patterns.push({Z,ks,ps,qs:Array.from({length:9},(_,i)=>i+1).filter(k=>!(mask>>(k-1)&1))});
}
if(patterns.length!==5||patterns.reduce((a,x)=>a+x.ps.length,0)!==5)throw Error("named charts");return patterns;})();

const primes=[];for(let n=2;n<=103;n++)if(primes.every(p=>p*p>n||n%p))primes.push(n);
const P=primes.filter(p=>p>2&&p<=100).reduce((v,p)=>v*BigInt(p),1n);
const A=Number(P%103n),B=Number(P%101n),M=10403;
const mod=(z,q)=>(z%q+q)%q;
const crt=(a,b)=>b+101*mod((a-b)*51,103);
const ord=x=>x.length===0?[[]]:x.flatMap((v,i)=>ord(x.filter((z,j)=>j!==i)).map(a=>[v,...a]));
let best=55480, sols=[],branches=0;
for(const {Z,ks,ps,qs} of patterns)for(const p of ps)for(const trials of ord(qs)){
 const residue=p.map((x,i)=>i<5?crt(mod(A*x,103),mod(B*trials[i]*(i-5),101)):mod(A*x,103));
 function go(i,S){
  branches++;
  if([3,5,7].some(q=>new Set([0,...S.map(x=>x%q)]).size===q))return;
  if(i<0){if(S[0]<best){best=S[0];sols=[];}if(S[0]===best)sols.push({Z,ks,p,trials,S});return;}
  let step=i===5?103:M;
  for(let x=residue[i]+step*Math.max(0,Math.ceil(((S[0]??0)+1-residue[i])/step));x<=best;x+=step){
   if(i===5&&x%101===0)continue;
   go(i-1,[x,...S]);
  }
 }
 go(5,[]);
}

if(best!==10216||sols.length!==6||
 sols.map(x=>x.S[5]).join()!=="103,309,618,721,1030,1236"||
 sols.some(x=>x.S.slice(0,5).join()!=="10216,7374,4209,3165,1243"))throw Error("minimizers");
const head=sols[0].S.map(x=>best-x);
for(let k=1;k<=10;k++){
 const bad=primes.filter(p=>p>2&&new Set(Array.from({length:106},(_,j)=>
   Number((BigInt(head[j]??best)+BigInt(j*k)*P)%BigInt(p)))).size===p);
 if(bad.join()!==(k<=4?"103":k<=9?"101":""))throw Error("literal endpoint replay");
}
```
