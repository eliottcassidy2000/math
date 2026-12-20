# Exact adjacency guard cutoffs for cap-seven Gilbreath runs

The [actual nine-transition run](https://github.com/eliottcassidy2000/math/blob/24325d1e24600a50cd68a1d53ec9d809c9a7df1a/research/euler-gilbreath-cap-seven-nine-at-trillion.js) has an omitted site whose least factor is 334177. That does not price what the shape can achieve in another phase. Its exact *least possible largest guard prime* is **37**. The cheapest ten-transition word needs only **31**. The unique fourteen-transition maximum `37651545154515673` has **exact cutoff 43**. A guard progression for it is
[
N \equiv 6746733276989507 \pmod{13082761331670030}.
]
The reflected phase is `6336028054680377` modulo the same modulus. All 56 omitted even offsets are forced composite for starts above 43; odd offsets are already even. All 18 marked linear forms remain admissible. Dickson would give infinitely many actual consecutive-prime hits in the progression. There is no unconditional hit asserted.

| Transitions | Number of shapes | Exact cutoff multiplicities |
|---:|---:|---|
| 9 | 12 | 23 (2), 29 (2), 31 (6), 37 (2) |
| 10 | 7 | 31 (1), 37 (6) |
| 11 | 4 | 37 (2), 41 (2) |
| 12 | 3 | 41 (2), 43 (1) |
| 13 | 2 | 43 (2) |
| 14 | 1 | 43 (1) |

At each prime an allowable residue class must avoid every marked offset. First remove holes covered by the forced prime classes. Next scan primes in increasing order; a state is the exact bitmask of residual holes covered so far. For each prime retain the old state or union it with one allowable class. This recurrence exhausts all phases and the first prime with a full mask is the optimum. For this catalog all forced primes are at most seven, by direct inspection through 23 and because there are at most 18 marks. The script also retains the smallest product among choices inside the optimal cutoff. Omitting a prime in the DP means not using it to cover holes, not requiring a forbidden phase there. At each unassigned prime the original marked offsets omit a residue, so the progression does not introduce an additional obstruction.

```js
const W0=1155, D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c));
const U=x=>[3,5,7,11].every(p=>x%p!==0);
function graph(H,R){
 let G=new Map;
 for(let u=0;u<W0;u++)if(U(u))
 for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++){
  if(!U(u-c)||!U(u-c-b)||!U(u-c-b-a)||D(a,b,c)%3!==R)continue;
  let L=[];
  for(let d=1;d<=H;d++)if(U(u+d)&&D(b,c,d)%3===R&&D(b,c,d)!==D(a,b,c))
   L.push(1000*((u+d)%W0)+100*b+10*c+d);
  G.set(1000*u+100*a+10*b+c,L);
 }
 return G;
}
function maxwalk(G){
 let memo=new Map,active=new Set;
 function h(x){if(memo.has(x))return memo.get(x);
  if(active.has(x))throw Error('cycle');active.add(x);
  let m=0;for(let y of G.get(x))m=Math.max(m,1+h(y));
  active.delete(x);memo.set(x,m);return m;
 }
 let m=-1;for(let x of G.keys())m=Math.max(m,h(x));return m;
}
function catalog(H,R,L){
 let G=graph(H,R),out=new Map;
 function rec(v,w,k,s){
  if(!k){if(!out.has(w))out.set(w,new Set);out.get(w).add(s);return;}
  for(let u of G.get(v))rec(u,w+(u%10),k-1,s);
 }
 for(let v of G.keys()){
  let w=String(v%1000),s=(Math.floor(v/1000)-[...w].reduce((z,c)=>z+ +c,0)+W0)%W0;
  rec(v,w,L,s);
 }
 return out;
}

const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(i=>p%i);
function guard(w){
 let O=[0];for(let g of w)O.push(O.at(-1)+2*+g);
 const H=Array.from({length:O.at(-1)/2},(_,i)=>2*i).filter(i=>!O.includes(i)),P=[],forced=[];
 for(let p=3;p<=43;p+=2)if(prime(p)){
  const mark=new Set(O.map(x=>x%p)), R=Array.from({length:p},(_,i)=>i).filter(i=>!mark.has(i));
  if(!R.length)throw Error("inadmissible");P.push([p,R]);if(R.length===1)forced.push([p,R[0]]);
 }
 if(forced.some(([p])=>p>7))throw Error("early wheel");
 const T=H.filter(h=>!forced.some(([p,r])=>h%p===r));if(T.length>=31)throw Error("wide mask");
 const F=(1<<T.length)-1;let M=new Map([[0,[1n,[]]]]);
 for(const [p,R] of P){
  const rr=new Map();for(const a of R){let t=0;T.forEach((h,i)=>{if(h%p===a)t|=1<<i});if(t)rr.set(t,a);}
  const N=new Map(M);
  for(const [m,[cost,path]] of M)for(const [t,a] of rr){
   if((m|t)===m)continue;const v=cost*BigInt(p),old=N.get(m|t);
   if(!old||old[0]>v)N.set(m|t,[v,[...path,[p,a]]]);
  }M=N;
  if(M.has(F)){
   const [cost,path]=M.get(F),Q=forced.concat(path);
   if(O.some(h=>Q.some(([q,a])=>h%q===a))||H.some(h=>!Q.some(([q,a])=>h%q===a)))throw Error("guard");
   let x=1n,m=2n;for(const [q,a] of Q){while((x+BigInt(a))%BigInt(q))x+=m;m*=BigInt(q);}
   return [w,p,String(x),String(m)];
  }
 }throw Error("cutoff >43");
}
if(maxwalk(graph(7,0))!==14)throw Error("ceiling");
const out=Array.from({length:6},(_,i)=>[...catalog(7,0,i+9).keys()].map(guard));
const expected=[[["376515451545",31],["376515451567",37],["765154515451",31],["765154515673",37],["651545154515",31],["515451545156",31],["154515451567",31],["545154515673",31],["724272427242",23],["724272427246",29],["242724272427",23],["642724272427",29]],[["3765154515451",37],["3765154515673",37],["7651545154515",37],["6515451545156",37],["5154515451567",37],["1545154515673",37],["7242724272427",31]],[["37651545154515",37],["76515451545156",41],["65154515451567",41],["51545154515673",37]],[["376515451545156",41],["765154515451567",43],["651545154515673",41]],[["3765154515451567",43],["7651545154515673",43]],[["37651545154515673",43]]];
if(JSON.stringify(out.map(A=>A.map(r=>r.slice(0,2))))!==JSON.stringify(expected))throw Error("census");
if(JSON.stringify(out.at(-1)[0].slice(2))!==JSON.stringify(["6746733276989507","13082761331670030"]))throw Error("CRT");
console.log(JSON.stringify(out,null,2));
```
