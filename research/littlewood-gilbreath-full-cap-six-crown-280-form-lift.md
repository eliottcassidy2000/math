# All twenty corners of the full cap-six crown on one parameter

The [cap-six pinned full fiber](https://github.com/eliottcassidy2000/math/blob/ec72f2fe6b11d247c6e4ab8af62ddc8fe1f5e601/research/riemann-gilbreath-cap-six-full-crown-determinant-two.md) at 824 mod 1155 has a 4×5 incidence matrix with fourteen ones and Smith factors 1,1,2. All twenty prefix–suffix concatenations, including the six rejected corners, fit into **one admissible 280-form family** on an additive 4×5 root grid. This is the whole full-fiber witness, not the [earlier 99-form minor lift](https://github.com/eliottcassidy2000/math/blob/f93766a878982b3de7ef72c0b3a600a8571c3e87/research/littlewood-gilbreath-crown-admissible-99-tuple-shore-guards.md). It preserves the exact endpoint and observation test used to select the fourteen tapes. The rejected tapes need not share the target observation or terminal register.

## Nine added guards

All offsets below are **full physical offsets** from the root, spanning 0 to 110. The old primes 3,5,7,11 leave 25 odd sites available and each corner keeps fourteen, so there are eleven holes. Six are common holes: 48,60,90,98,104,108. Two more depend on the prefix, and three on the suffix. To choose the root residue at a guard prime, negate the hole in this table modulo that prime.

| Prime | Guarded hole or rule |
|---:|---|
| 19 | 60 and 98 together |
| 43 | 104 and 18 together in the first two rows; 48 in the last two |
| 47 | 48 in the first two rows; 108 and 14 together in the last two |
| 113 | 108 in the first two rows; 104 in the last two |
| 127 | 90 |
| 131 | 24 in rows 1 and 3; 20 in rows 2 and 4 |
| 137,139,149 | The three suffix holes in increasing order |

The suffix-hole lists are (50,74,84), (42,74,84), (38,74,84), (38,54,68), (38,50,68). The first two branches of the guard at 43 and the last two branches at 47 change function with the row: when not guarding a pair, they cover a common hole. This controlled sharing saves a prime compared with treating prefix and exterior guards independently.

At least eight guards are necessary even without restricting phases to a shore. In the first row and fourth column (an accepted corner), the only double guards are 13 covering 38/90, 19 covering 60/98, 37 covering 24/98, and 43 covering 18/104. No triple is possible. The two double guards at 19 and 37 overlap, so there is a saving of at most three from using eleven distinct single guards. This gives the bracket **8–9**, not an exact global guard optimum.

## Admissibility and count

The union of retained offsets has nineteen positions and omits a residue at every prime. For the non-guard primes through 280 use the least common safe residue. At each guard prime the phase depends on at most one shore, so CRT lifts the phases to a common root plus additive row and column shifts. As in the [additive CRT criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/447d3c0375ef23653f8f9ab4cb81683283f05184/concepts/marked-path-jet-comparison/gilbreath-additive-crt-local-criterion-five-way-bypass.md), adding large multiples of the period to the shifts makes the blocks disjoint without changing any residues. All 280 retained linear forms miss 0 at primes in the period; any remaining prime exceeds 280, so cannot be exhausted. Every skipped site is divisible by a named prime throughout the progression. Dickson would therefore realize all twenty consecutive-prime blocks with the same parameter value, including a conditional realization of the full marked Smith test. No actual occurrence is asserted.

## Exact replay

```js
const out=(()=>{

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
function phase(p,i,j){
 if(p===2)return 1;
 if(old.includes(p))return 824%p;
 const u={19:60,43:i<2?104:48,47:i<2?48:108,113:i<2?108:104,127:90,131:i%2?20:24,137:Q[j][0],139:Q[j][1],149:Q[j][2]};
 return p in u?mod(-u[p],p):Array.from({length:p},(_,r)=>r).find(r=>U.every(t=>mod(t+r,p)));
}
const primes=[19,43,47,113,127,131,137,139,149];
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
let double=new Set();
for(let p of P.filter(p=>p>11&&p<=110))for(let t of H[0][3])if(T[0][3].every(x=>mod(x-t,p))){
 let h=H[0][3].filter(x=>!mod(x-t,p));if(h.length>1)double.add([p,...h].join());
}
if([...double].join(";")!=="13,38,90;19,60,98;37,24,98;43,18,104")throw Error("lower bound");
return {Q,forms:tuple.size,accepted,common};
})();
if(out.forms!==280||out.accepted!==14)throw Error("joint lift");
```
