# All 15,360 signed Brier classes avoid prime powers on all four rays

The signed, translated and inverted closures, including the admissible local sign-lock flips, of the documented 19-guard fixed-phase and 18-guard mobile-order-40 families have respectively **11,520** and **3,840** distinct CRT classes. For every positive coefficient k in any of those classes and every n≥1, none of
```
|k−2^n|, k+2^n, k·2^n−1, k·2^n+1
```
is a prime power, including exponent one. **No auxiliary congruence** is used. This is not a census of the much larger family of all free-phase minimum covers.

The [earlier base-class check](https://github.com/eliottcassidy2000/math/blob/29b045f5838862471a6de98116e43bfccb7b8985/research/cauchy-brier240-19-prime-progressions-no-signed-prime-powers.md) used a single refuting modulus for each hypothetical equality. [Neményi](https://github.com/eliottcassidy2000/math/blob/6c874f17619279f256bc6f68e4e11c79d1219fd3/research/nemenyi-brier240-no-auxiliary-modulus-obstinate-closures.md#stronger-statement-on-the-multiplicative-rays) settled both multiplicative rays over these full closures, and [Euclid](https://github.com/eliottcassidy2000/math/blob/000ca3ec7ccba4e582cea9e00139d7792b772082/research/euclid-brier18-dihedral-prime-power-two-probe.md#extension-to-the-other-admissible-local-sign-lift) used the simultaneous-exponent test to settle all four rays for the 18-guard part. The new part here is the **full 19-guard closure on the additive rays**, including the local flips. The same sixteen small guard primes, all ≤1321, also independently recover the other exclusions.

## Keep the exponent, not just membership

For a given signed expression E, a prime-power equality has already lost if two distinct guard primes divide E. With just one marked divisor q, the only possible equality is E=ε q^j. Fix ε (both signs are checked for the additive rays; the multiplicative expressions are positive). For a small test p≠q, list the finite residues of successive powers of q. If the required residue is absent, this single p refutes the equality. If it is present, it identifies a residue class j≡a_p mod d_p, where d_p is the period of that particular orbit. Two individually permissible residues still refute a single common j whenever their classes disagree modulo gcd(d_p,d_r). In the audit every last survivor of individual orbit membership has such a two-modulus incompatibility.

For the additive rays alone, **592** candidate tuples in the 18-guard closure and **1,856** in the 19-guard closure survive all individual small tests (counted over signed expressions, phases, sign of the proposed power, and coefficient class). None survives jointly. These are counts of *hypothetical representations*, not counts of coefficient classes. Counting coefficient classes gives:

| Family | Four-ray classes certified with the original five probes separately | With all sixteen separately | With at most two of the sixteen jointly |
|---|---:|---:|---:|
| Mobile 18 guards | 112 | 3,032 | 3,840 |
| Fixed 19 guards | 336 | 9,088 | 11,520 |

For arithmetic orientation, the additive expression k+s·2^n and the multiplicative expression k·2^{−n}+s have the same guard divisor set modulo the selected primes, since multiplying the former by 2^{−n} gives the latter. Here −n is only a **phase index modulo 240**, not a negative allowed input exponent. Thus the exact same sole-base hypothesis can be checked twice with the appropriate required local residues. All sixteen test primes already belong to each bank; this operation adds neither a new covering prime nor a modulus to the coefficient progression.

This is the concrete common-object issue in the [coupled clock notes](https://github.com/eliottcassidy2000/math/commit/6a6c0a279eb4fb4de5f9745cde4c4a675d0836e3): two orbits describe a shared variable only after the compatible phase is retained. The [marked one-owner implication certificate](https://github.com/eliottcassidy2000/math/commit/d543a740d6ebda8bf20fecb93c13f627c78e821ca) and [common-error certificate archive](https://github.com/eliottcassidy2000/math/commit/df60d6dc2ec120b633ef68d7a45da0f6cec0f398) give parallel warnings about separately feasible marginal tests. In this calculation the joint contradiction is just a named gcd incompatibility, not an analytic statement about primes or elliptic zeros.

## Exact replay

The closure construction is the pinned progression generator above. The orbit audit uses only the named, small arithmetic alphabets.

```js
const R=(()=>{
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61681,40,7,27],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]];
const N=240,news=[[257,16],[97,48],[673,48],[4278255361,80],[394783681,240],[46908728641,240]],pool=news.slice(3),holes=[78,198];
const mod=(x,p)=>(x%p+p)%p;
function inv(a,m){let r=a,s=m,u=1n,v=0n;while(s){let q=r/s;[r,s]=[s,r-q*s];[u,v]=[v,u-q*v];}if(r!==1n)throw Error("inverse");return (u%m+m)%m;}
function pow(a,b,m){let r=1n;for(;b;b>>=1n,a=a*a%m)if(b&1n)r=r*a%m;return r;}
function crt(rows,mask){let k=1n,M=2n;for(let i=0;i<rows.length;i++)if(mask>>i&1){const [pp,d,r,s]=rows[i],p=BigInt(pp),x=r!==null?inv(pow(2n,BigInt(r),p),p):p-inv(pow(2n,BigInt(s),p),p);let h=modBig((x-k)*inv(M%p,p),p);k+=M*h;M*=p;}return [String(k),String(M)];}
const modBig=(x,p)=>(x%p+p)%p,pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function scan(rows){
 let C=[[],[]],hits=[],loss=Array(rows.length).fill(0);
 for(let s=0;s<2;s++)for(let e=0;e<N;e++){let m=0;for(let i=0;i<rows.length;i++)if(rows[i][2+s]!==null&&e%rows[i][1]===rows[i][2+s])m|=1<<i;if(!m)throw Error("hole");C[s][e]=pop(m);hits.push(m);if((m&(m-1))===0)loss[Math.log2(m)]++;}
 const clauses=[...new Set(hits)].filter(m=>!hits.some(z=>z!==m&&(m&z)===z));let mandatory=clauses.filter(m=>pop(m)===1).reduce((a,b)=>a|b,0),best=rows.length,sets=[];
 function go(m){if(pop(m)>best)return;let missing=clauses.filter(z=>!(z&m));if(!missing.length){let c=pop(m);if(c<best){best=c;sets=[];}if(!sets.includes(m))sets.push(m);return;}let z=missing.reduce((a,b)=>pop(a)<pop(b)?a:b);for(let i=0;i<rows.length;i++)if(z>>i&1)go(m|(1<<i));}
 go(mandatory);
 let keys=sets.map(m=>({mask:m,primes:rows.filter((_,i)=>m>>i&1).map(x=>x[0]),crt:crt(rows,m)}));
 return {rows,loss,mandatory:rows.filter((_,i)=>mandatory>>i&1).map(x=>x[0]),best,keys,J:C[0].filter((x,e)=>x>=2&&C[1][e]>=2).length,S:C[0].filter(x=>x>=2).length+C[1].filter(x=>x>=2).length,worst:Math.max(...loss),crt:crt(rows,(1<<rows.length)-1)};
}
let result=[];
for(const r16 of [7,15])for(const flip of [0,1]){
 const p48=r16===7?[15,47]:[23,39];if(flip)p48.reverse();
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){
  let rows=A.concat([[257,16,r16,(r16+8)%16],[97,48,p48[0],(p48[0]+24)%48],[673,48,p48[1],(p48[1]+24)%48]]);
  for(const [k,h] of [[i,78],[j,198]]){let [p,d]=pool[k],r=mod(h-d/2,d);rows.push([p,d,r,(r+d/2)%d]);}
  result.push(scan(rows));
 }
}
return result;})();
if(R.length!==24||R.some(z=>z.best!==19||z.mandatory.length!==19||
 z.rows.filter(r=>!z.mandatory.includes(r[0])).map(r=>r[0]).join()!=="61681"))throw Error("mandatory");
const min=R.flatMap(z=>z.keys).reduce((a,b)=>BigInt(a.crt[0])<BigInt(b.crt[0])?a:b);
if(min.crt[0]!=="6131565707098805362112548274034784407100793319781766953"||
 min.crt[1]!=="81420286716504233181663290937363683460661484001683589570")throw Error("minimum");
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]];
 
const rows18=[];
for(const r of [7,15])for(const swap of [false,true]){
 const k=r===7?[15,47]:[23,39];if(swap)k.reverse();
 rows18.push(A.concat([[61681,40,18,38],[257,16,r,(r+8)%16],[97,48,k[0],(k[0]+24)%48],[673,48,k[1],(k[1]+24)%48]]));
}
function signedScan(rowsList,groups,dihedral=true){
 const support=new Map;
 for(const [i,rows] of rowsList.entries()){
   const P=rows.map(x=>x[0]),perm=P.map((p,j)=>j).sort((a,b)=>P[a]-P[b]),Q=perm.map(j=>P[j]);
   const pool=support.get(Q.join())??{P:Q,Z:new Map};support.set(Q.join(),pool);
   const w=rows.map(([p,d,r,s])=>{let x=1,k=(d-(r??s))%d;for(let i=0;i<k;i++)x=2*x%p;return r===null?p-x:x;});
   for(const f of groups(P))for(const flip of (dihedral?[0,1]:[0])){
    const c=perm.map(j=>{const p=P[j],q=BigInt(p);let x=BigInt(f.includes(p)?p-w[j]:w[j]);if(flip){let n=q-2n,a=x,b=1n;for(;n;n>>=1n,a=a*a%q)if(n&1n)b=b*a%q;x=b;}return Number(x);});
    for(let t=0;t<240;t++){
     const key=c.join();const prev=pool.Z.get(key);
     if(!prev)pool.Z.set(key,{i,t,c:c.slice(),negative:f.length>0});
     else if(!f.length)prev.negative=false;
     for(let j=0;j<Q.length;j++)c[j]=(c[j]+(c[j]&1)*Q[j])/2;
    }
   }
 }
 let classes=0,positive=0,bad=0;
 for(const {P,Z} of support.values()){
  classes+=Z.size;positive+=[...Z.values()].filter(x=>!x.negative).length;
  const H=P.map(q=>{let r=1;return Array.from({length:240},()=>{const v=r;r=2*r%q;return v;});});
  for(const p of P)for(const s of [-1,1])for(let e=0;e<240;e++){
   const key=P.map((q,j)=>(H[j][e]+s*(p%q)+q)%q).join();
   if(Z.has(key))bad++;
  }
 }
 return {classes,positive,bad,support};
}
const G=P=>Array.from({length:8},(_,s)=>P.filter(p=>s>>([257,97,673].includes(p)?1:[61681,4562284561].includes(p)?2:0)&1));
const one=signedScan(rows18,G);
const rows19=R.map(x=>x.rows.filter(r=>r[0]!==61681));
const F=P=>Array.from({length:8},(_,s)=>P.filter((q,j)=>s>>(j<14?0:j<17?1:2)&1));
const two=signedScan(rows19,F);

function auditClosure(S){
 const local=[3,5,7,11,13,17,31,41,61,97,151,241,257,331,673,1321], chosen=[3,7,31,151,1321];
 const gcd=(x,y)=>{while(y)[x,y]=[y,x%y];return x;}, mod=(x,p)=>(x%p+p)%p;
 const res={supports:[],good:[0,0,0],both:[0,0,0],mult:[0,0,0],survivorsOne:0,survivorsJoint:0,examples:[]};
 for(const {P,Z} of S.support.values()){
  const H=P.map(p=>{let r=1;return Array.from({length:240},()=>{const a=r;r=2*r%p;return a;});});
  const J=local.map(p=>P.indexOf(p));if(J.includes(-1))throw Error("menu missing");
  const O=P.map(q=>local.map(p=>{
   if(q===p)return null;const a=q%p,T=Array(p).fill(-1);T[1]=0;let k=1;
   for(let x=a;x!==1;x=x*a%p)T[x]=k++;
   return {T,k};
  }));
  const L={n:Z.size,good:[0,0,0],both:[0,0,0],mult:[0,0,0],sn:0,sj:0};
  function compare(h,residue,pref){
   let direct=false, any=false, mismatch=false;const a=[];
   for(let j=0;j<local.length;j++){
    const o=O[h][j];if(!o)continue;
    const r=o.T[residue[j]];
    if(r<0){any=true;if(chosen.includes(local[j]))direct=true;continue;}
    if(!any&&!mismatch){for(const [s,k] of a)if((r-s)%gcd(k,o.k)!==0){mismatch=true;break;}a.push([r,o.k]);}
   }
   return [direct,any,any||mismatch];
  }
  for(const {c} of Z.values()){
   const ok=[true,true,true],okMul=[true,true,true];
   for(const s of [-1,1])for(let n=0;n<240;n++){
    let h=-1,ct=0;
    for(let i=0;i<P.length;i++)if(c[i]+s*H[i][n]===0||c[i]+s*H[i][n]===P[i]){h=i;if(++ct===2)break;}
    if(ct===0)throw Error("missing cover");
    if(ct!==1)continue;
    const r=J.map((i,j)=>mod(c[i]+s*H[i][n],local[j]));
    const inv=J.map((i,j)=>H[i][(240-n)%240]);
    for(const e of [-1,1]){
     const z=compare(h,r.map((x,j)=>mod(e*x,local[j])));
     for(let m=0;m<3;m++)ok[m]&&=z[m];
     if(!z[1]){L.sn++;if(!z[2]){L.sj++;if(res.examples.length<6)res.examples.push({P,c,s,n,e,q:P[h]});}}
    }
    const z=compare(h,r.map((x,j)=>(x*inv[j])%local[j]));
    for(let m=0;m<3;m++)okMul[m]&&=z[m];
   }
   for(let m=0;m<3;m++){L.good[m]+=Number(ok[m]);L.mult[m]+=Number(okMul[m]);L.both[m]+=Number(ok[m]&&okMul[m]);}
  }
  for(let m=0;m<3;m++){res.good[m]+=L.good[m];res.mult[m]+=L.mult[m];res.both[m]+=L.both[m];}
  res.survivorsOne+=L.sn;res.survivorsJoint+=L.sj;res.supports.push(L);
 }
 return res;
}
const x=auditClosure(one),y=auditClosure(two);
if(x.both.join()!=="112,3032,3840"||y.both.join()!=="336,9088,11520"||
 x.survivorsOne!==592||y.survivorsOne!==1856||x.survivorsJoint||y.survivorsJoint)
 throw Error(JSON.stringify([x,y]));
```
