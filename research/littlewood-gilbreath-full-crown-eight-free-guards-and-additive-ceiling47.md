# Eight guards with free roots, and a ceiling of 47 with additive roots

For the [280-form full cap-six crown lift](https://github.com/eliottcassidy2000/math/blob/6755103f23d03ae7a90bcbfc2a5150b4b7528453/research/littlewood-gilbreath-full-cap-six-crown-280-form-lift.md), there are two improvements. All prime occurrences still depend on Dickson; the unconditional results are CRT certificates.

**Additive roots.** Use the same row/column phase rules as before. Replace the six guards 113,127,131,137,139,149 by **37,17,23,29,31,41**, respectively. Now the nine-guard bank has largest prime 47, not 149. To verify the replacement, each of the six jobs only needs a prime whose phase avoids every retained point in the same selected row or column. This gives a bipartite matching of distinct primes to jobs. The following are the available candidates through 47 after reserving 19,43,47; the listed replacement is an injective selection:
```
37,41
17,23,31,37
23,29,31,37
29,31,37,41
29,31,41
29,31,37,41
```
The ceiling is an upper bound for the full additive problem, not a lower bound.

**Free roots.** Drop only the additive relation between the twenty roots, still demanding a common linear parameter, disjoint blocks, and the same local cap-six incidence calculation. Exactly **eight** new guard primes now suffice. The lower bound from the admitted corner in row 1, column 4 still applies. For the upper bound, use 13 and 19, and switch the active prefix double guard between 43 and 47. In columns 1–3, 13 guards 48 and 74; in columns 4–5 it guards 38 and 90. Prime 19 always guards 60 and 98. In rows 1–2, 43 guards 18 and 104; in rows 3–4, 47 guards 14 and 108. The inactive one of 43 and 47 covers the remaining shared hole 90 or 48, depending on the column. Exactly four holes per corner are left; use 113,127,131,137, all exceeding the block diameter. Unlike the nine-guard construction, the inactive prime's phase can depend on both indices and need not be additive. CRT independently on the twenty origins still gives twenty affine functions of a *single* parameter and one admissible tuple of 280 forms. The smallest additive guard count is still between eight and nine.

## Replays

The first block checks the reduced additive certificate and all twenty incidence entries. The second checks the free eight-guard certificate.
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
 const u={19:60,43:i<2?104:48,47:i<2?48:108,37:i<2?108:104,17:90,23:i%2?20:24,29:Q[j][0],31:Q[j][1],41:Q[j][2]};
 return p in u?mod(-u[p],p):Array.from({length:p},(_,r)=>r).find(r=>U.every(t=>mod(t+r,p)));
}
const primes=[17,19,23,29,31,37,41,43,47];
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
if(out.forms!==280||out.accepted!==14)throw Error("additive certificate");
```
```js
const free=(()=>{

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

const G=[13,19,43,47,113,127,131,137];
const Pp=P;
const commonPhase=p=>p===2?1:old.includes(p)?824%p:Array.from({length:p},(_,r)=>r).find(r=>U.every(x=>mod(r+x,p)));
function local(i,j){
 const a=j<3?48:38,b=j<3?90:48;
 const guards={13:a,19:60,43:i<2?104:b,47:i<2?b:108};
 const holes=H[i][j].filter(t=>[13,19,43,47].every(p=>mod(t-guards[p],p)));
 if(holes.length!==4)throw Error("fresh holes");
 for(let k=4;k<8;k++)guards[G[k]]=holes[k-4];
 return guards;
}
function CRT(get,j,i){
 let a=0n,m=1n;
 for(let p of Pp){let q=BigInt(p),r=BigInt(get(p));while(a%q!==r)a+=m;m*=q;}
 return a+(3n*BigInt(5*i+j)+1n)*m;
}
let forms=new Set;
for(let i=0;i<4;i++)for(let j=0;j<5;j++){
 const g=local(i,j),phase=p=>p in g?mod(-g[p],p):commonPhase(p);
 const root=CRT(phase,j,i);
 for(let t=0;t<=110;t+=2){
  const x=root+BigInt(t),count=Pp.filter(p=>x%BigInt(p)===0n).length;
  if(T[i][j].includes(t)){if(count)throw Error("retained");forms.add(x);}
  else if(!old.concat(G).some(p=>x%BigInt(p)===0n))throw Error("hole");
 }
}
if(forms.size!==280)throw Error("collision");
return forms.size;
})();
if(free!==280)throw Error("free roots");
```
