# Five more prime guards compress the exceptional hot-run classes

The [parity-free sixth-difference bound](https://github.com/eliottcassidy2000/math/blob/879979a09593ed26d2b5ac57f8d905b74ae35852/research/gilbreath-parity-free-two-band-hot-runs-depth-six-through-fourteen.md) considers consecutive primes with half-gaps in {B,B+1,B+2,B+H,B+H+1,B+H+2}. A hot cell is a sixth absolute difference of the half-gaps exceeding 10. Here the only target is compressing the exceptional base-gap classes at H=13 and H=14, without an output-parity assumption.

* At H=13, adding prime 11 alone gives a logarithmic bound except at B=150,570,990 mod 1155, where the available exponents are 2,4,2. So the former classes B=0 and 90 mod 105 are now entirely logarithmic. Using five added guards restricts possible exceptions to 88,179 classes modulo 111,546,435. Of those exponents, 88,176 are at most 2, two at most 3, and just one at most 4.
* At H=14, let M=111,546,435 = 105·11·13·17·19·23. Every B has a logarithmic bound except possibly the five classes defined by
     
        4B+17=0,   4B+47=0,   2B+17=0,   2B+15=0,   B+8=0 (mod M).
     
  In those five classes there is still a squared-log upper bound. This is a restriction on where the logarithmic **certificate** fails, not an assertion that any exceptional prime run reaches squared-log length.

## Selective state-space lift

In the modulus-105 graph, the only unresolved strongly connected components are those with no singleton phase of the constant-drift certificate. Encode a vertex by 105 times its six-letter code, plus its modulus-105 address. Retain only the internal edges of those components: 26 base components with 4,320 vertices at H=13, and 40 with 5,984 vertices at H=14. A cycle in a lifted graph projects to a cycle in the old graph, so no lifted obstruction can move through distinct base components on one cycle. The easy components still satisfy their old bounds. During a genuine prime run, at most eight hot windows touch the new guard prime q; discard them at a constant cost.

For each selected component and each B mod 105q over its base class, attach one extra address residue mod q to each vertex. From the edge's two six-letter labels recover the full seven-gap word and delete the edge if one of its eight addresses is zero in the extra residue. This is exactly the lift of the supported component by the additional witness, without enumerating every state at modulus 105q. Use one graph per added q, not a single graph at the enormous product modulus. If any tested graph bounds a residue class by a palette of k phases, then that exponent works on the corresponding subclass at the larger CRT modulus. Thus at a common residue take the **minimum** available exponent; to remain exceptional the base class must survive every test. For H=14, each q leaves exactly one lift of each of the five old exceptional classes, and the affine equations displayed above identify those lifts consistently at every q. This connects the finite-drift proof to the archive's [CRT finite-checkpoint comparison](https://github.com/eliottcassidy2000/math/blob/29b3e2a1d3dcf8d278ca4f14111faf4948a00700/research/gilbreath-rational-drift-odd-prime-phase-compression.md): projection is allowed before a new guard is imposed, but the edge must still remember its seven actual gaps.

## Reproducibility

Run the following JavaScript (Node may need a larger recursion stack). Its local exceptions are pairs [base residue, largest surviving phase palette], and all tested drifts remain scalar. The CRT census is an intersection, not multiplication of unrestricted counts.

```js
function bank(H,d=6,T=10){
 const L=6**d, words=[];
 for(let j=0;j<6*L;j++){
  let q=j,t=new Uint8Array(d+1),a=new Uint16Array(d+1);
  for(let i=d;i>=0;i--){t[i]=q%6;q=(q/6)|0;a[i]=t[i]%3+(t[i]>=3?H:0);}
  for(let r=d;r>0;r--)for(let i=0;i<r;i++)a[i]=Math.abs(a[i+1]-a[i]);
  if(a[0]>T)words.push([Math.floor(j/6),j%L,t,a[0]]);
 }
 return words;
}
function check(H,P,bs){
 const L=6**6,V=L*P,words=bank(H);
 const counts={},badB=[],notAPB=[],hard=[];let maxC=0,maxA=0,maxphase=0,maxcycperiod=0,minmin=10,maxsize=0;
 const ok=Array(P).fill(0).map((_,i)=>i%3&&i%5&&(P===15||i%7));
 const units=ok.map((v,i)=>v?i:-1).filter(i=>i>=0);
 for(const B of bs){
  let st=Array.from({length:6},(_,i)=>2*(B+(i>=3?H:0)+i%3)%P);
  const E=new Map();
  for(const [a,b,t] of words){
   let sums=[0];for(const i of t)sums.push((sums.at(-1)+st[i])%P);
   for(const q of units)if(sums.every(s=>ok[(q+s)%P])){
    const u=a*P+q,v=b*P+(q+sums[1])%P;
    if(!E.has(u))E.set(u,[]);
    if(!E.has(v))E.set(v,[]);
    E.get(u).push(v);
   }
  }
  let idx=0,stack=[],I=new Map(),J=new Map(),ids=new Map(),C=[];
  function dfs(u){
    I.set(u,++idx);let j=idx;stack.push(u);
    for(const v of E.get(u)){if(!I.has(v)){dfs(v);j=Math.min(j,J.get(v));} else if(!ids.has(v))j=Math.min(j,I.get(v));}
    J.set(u,j);
    if(j===I.get(u)){let v,S=[];do{v=stack.pop();S.push(v);ids.set(v,C.length);}while(v!==u);C.push(S);}
  }
  for(const u of E.keys())if(!I.has(u))dfs(u);
  const ca=[],cc=[];let bbad=0,bnap=0;
  const gcd=(a,b)=>b===0?a:gcd(b,a%b);
  for(let i=0;i<C.length;i++){
    const S=C[i],cycle=S.length>1||E.get(S[0]).includes(S[0]);
    let aa=0,c=0;
    for(const u of S)for(const v of E.get(u)){const k=ids.get(v);if(k!==i){aa=Math.max(aa,ca[k]);c=Math.max(c,cc[k]);}}
    ca.push(aa+!cycle);cc.push(c+cycle);maxA=Math.max(maxA,ca[i]);maxC=Math.max(maxC,cc[i]);
    if(!cycle)continue;
    maxsize=Math.max(maxsize,S.length);
    let A=new Map([[S[0],[0,0,0]]]),Q=[S[0]],D=[];
    for(let k=0;k<Q.length;k++){
      const u=Q[k],l=Math.floor(u/(P*6**5)),[t,a,b]=A.get(u),w=[t+1,a+(l>=3?1:0),b+l%3];
      for(const v of E.get(u))if(ids.get(v)===i){if(!A.has(v)){A.set(v,w);Q.push(v);}else D.push(w.map((n,j)=>n-A.get(v)[j]));}
    }
    const r=D.find(d=>d[0]),p=D.reduce((g,d)=>gcd(g,Math.abs(d[0])),0);maxcycperiod=Math.max(maxcycperiod,p);
    if(D.some(([t,a,b])=>(a*H+b)*r[0]!==t*(r[1]*H+r[2]))){bbad++;continue;}
    const L=Array.from({length:p},()=>new Set());
    for(const [t,a,b] of A.values())L[t%p].add((a*H+b)*r[0]-t*(r[1]*H+r[2]));
    const m=Math.min(...L.map(s=>s.size));counts[m]=(counts[m]??0)+1;if(m>1){bnap++;hard.push({B,E:S.map(u=>[u,E.get(u).filter(v=>ids.get(v)===i)])});}
  }
  if(bbad)badB.push([B,bbad]);if(bnap)notAPB.push([B,bnap]);
 }
 return hard;
}
function lift(H,q,bs,hard){const P=q*105;
 const L=6**6,V=L*P,words=[];
 const counts={},badB=[],notAPB=[],spread={};let maxC=0,maxA=0,maxphase=0,maxcycperiod=0,minmin=10,maxsize=0;
 const ok=Array(P).fill(0).map((_,i)=>i%3&&i%5&&(P===15||i%7));
 const units=ok.map((v,i)=>v?i:-1).filter(i=>i>=0);
 for(const B of bs){
  let st=Array.from({length:6},(_,i)=>2*(B+(i>=3?H:0)+i%3)%P);
 const E=new Map();
 for(const [u,vs] of hard.E) for(const v of vs){
  let n=Math.floor(u/105), z=new Array(7);
  for(let i=5;i>=0;i--){z[i]=n%6;n=Math.floor(n/6);}
  z[6]=Math.floor(v/105)%6;
  const Q=[0];for(const l of z)Q.push((Q.at(-1)+st[l])%q);
  for(let i=1;i<q;i++)if(Q.every(d=>(i+d)%q!==0)){
   const U=u*q+i,V=v*q+(i+Q[1])%q;
   if(!E.has(U))E.set(U,[]);
   if(!E.has(V))E.set(V,[]);
   E.get(U).push(V);
  }
 }
  let idx=0,stack=[],I=new Map(),J=new Map(),ids=new Map(),C=[];
  function dfs(u){
    I.set(u,++idx);let j=idx;stack.push(u);
    for(const v of E.get(u)){if(!I.has(v)){dfs(v);j=Math.min(j,J.get(v));} else if(!ids.has(v))j=Math.min(j,I.get(v));}
    J.set(u,j);
    if(j===I.get(u)){let v,S=[];do{v=stack.pop();S.push(v);ids.set(v,C.length);}while(v!==u);C.push(S);}
  }
  for(const u of E.keys())if(!I.has(u))dfs(u);
  const ca=[],cc=[];let bbad=0,bnap=0;
  const gcd=(a,b)=>b===0?a:gcd(b,a%b);
  for(let i=0;i<C.length;i++){
    const S=C[i],cycle=S.length>1||E.get(S[0]).includes(S[0]);
    let aa=0,c=0;
    for(const u of S)for(const v of E.get(u)){const k=ids.get(v);if(k!==i){aa=Math.max(aa,ca[k]);c=Math.max(c,cc[k]);}}
    ca.push(aa+!cycle);cc.push(c+cycle);maxA=Math.max(maxA,ca[i]);maxC=Math.max(maxC,cc[i]);
    if(!cycle)continue;
    maxsize=Math.max(maxsize,S.length);
    let A=new Map([[S[0],[0,0,0]]]),Q=[S[0]],D=[];
    for(let k=0;k<Q.length;k++){
      const u=Q[k],l=Math.floor(u/(P*6**5)),[t,a,b]=A.get(u),w=[t+1,a+(l>=3?1:0),b+l%3];
      for(const v of E.get(u))if(ids.get(v)===i){if(!A.has(v)){A.set(v,w);Q.push(v);}else D.push(w.map((n,j)=>n-A.get(v)[j]));}
    }
    const r=D.find(d=>d[0]),p=D.reduce((g,d)=>gcd(g,Math.abs(d[0])),0);maxcycperiod=Math.max(maxcycperiod,p);
    if(D.some(([t,a,b])=>(a*H+b)*r[0]!==t*(r[1]*H+r[2]))){bbad++;continue;}
    const L=Array.from({length:p},()=>new Set());
    for(const [t,a,b] of A.values())L[t%p].add((a*H+b)*r[0]-t*(r[1]*H+r[2]));
    const m=Math.min(...L.map(s=>s.size));counts[m]=(counts[m]??0)+1;if(m>1){bnap++;spread[B]=Math.max(spread[B]??1,m);}
  }
  if(bbad)badB.push([B,bbad]);if(bnap)notAPB.push([B,bnap]);
 }
 return {counts,badB,notAPB,spread};
}
const Q=[11,13,17,19,23];
for(const [H,source] of [[13,[[0,3],[45,4],[90,3]]],[14,[[22,2],[44,2],[45,2],[67,2],[97,2]]]]){
 const hard=check(H,105,source.map(x=>x[0]));
 let M=105,A=new Map(source);
 for(const q of Q){
  const E=new Map();
  for(const h of hard){
   const x=lift(H,q,Array.from({length:q},(_,k)=>h.B+105*k),h);
   if(x.badB.length)throw Error("unequal drift");
   for(const [b,z] of Object.entries(x.spread))E.set(+b,Math.max(E.get(+b)??1,z));
  }
  const T=new Map();
  for(const [b,z] of A)for(let k=0;k<q;k++){
   const x=b+k*M, u=E.get(x%(105*q));if(u)T.set(x,Math.min(z,u));
  }
  M*=q;A=T;
 }
 const counts={};for(const v of A.values())counts[v]=(counts[v]??0)+1;
 if(M!==111546435||JSON.stringify(counts)!==(H===13?'{"2":88176,"3":2,"4":1}':'{"2":5}'))throw Error("CRT");
 if(H===14)for(const b of A.keys())
   if(![4*b+17,4*b+47,2*b+17,2*b+15,b+8].some(v=>v%M===0))throw Error("affine recipes");
 console.log(H,M,counts);
}
```

This is an all-height result for the restricted six-letter alphabet and the specified band distances. It neither asserts that the exceptional classes are attained by long actual prime runs nor gives a leading-column theorem.
