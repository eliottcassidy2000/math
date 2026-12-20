# No auxiliary modulus is needed for the signed Brier closures

The mod-127 lift in the [first construction](https://github.com/eliottcassidy2000/math/blob/ed388b31a63121270c4550d9753fdce807018b8d/research/nemenyi-brier240-obstinate-primes-translated-nineteen-guard.md) is sufficient, but unnecessary for its underlying classes. In fact **all 11,520 classes** in the signed, translated and inverted closure of the optimal fixed-base 19-guard templates are already two-sided obstinate. The same holds for **all 3,840 classes** in the corresponding closure of the four optimal mobile 18-guard templates, including all their admissible sign-lock flips. Every class contains infinitely many primes by Dirichlet. This does not assert primality of a least representative.

## Reverse the exception test

A signed Brier cover makes (k\pm2^m) divisible by a selected guard, by reflecting the exponent. If the nonzero absolute difference (|k-2^m|) were itself prime, that guard could only equal it. Thus it would have to be (k=2^m\pm p) for one of the named guards (p). Since all guard orders divide 240, the entire vector of residues of (2^m\pm p) on the guard support depends only on (m\bmod240).

For each of the four distinct guard supports, form this exception inventory first: at most (2\cdot240\cdot19) residue vectors per support. Separately canonicalize each allowed Brier class as its full sorted-prime residue vector. The intersection is empty on every support. The argument includes both signs of the equality, does not assume a unique covering prime, and even tests against all guards rather than only those assigned to the minus lane. The sum (k+2^m) cannot equal a guard since the smallest positive representatives below are already larger than every guard. For exponent zero the same conclusions follow from parity (the exceptional value 2 cannot occur at these large coefficients). All classes are primitive because every guard residue is nonzero and coefficients are odd.

## Closures and least representatives

The 19-guard seed templates are from [the fixed-base optimum](https://github.com/eliottcassidy2000/math/blob/38fa2ed7d7ba18f46363f742c69eea85ea4b6b20/research/brier240-fixed-template-global-nineteen-guard-optimum.md). Their three sign blocks are the 14 old guards, 257/97/673, and the two long guards, [as classified by Weil](https://github.com/eliottcassidy2000/math/blob/a8c74bd5332b27e514cc323891eba5d7d6533987/research/weil-brier240-sign-lock-and-sharp-noisy-parity-reads.md). The 18-guard seeds are from [the mobile 61681 optimum](https://github.com/eliottcassidy2000/math/blob/2132d6c87268197fc92961df5ad21bfcab64834f/research/lagrange-brier240-mobile-order40-eighteen-guard-optimum.md); their sign blocks have sizes 13,3,2, with [the final block 61681/4562284561](https://github.com/eliottcassidy2000/math/blob/95dbc7dc86817f4e04a965cc5b91f83b546a16d4/research/gauss-brier18-sign-lock-four-mask-noise.md). Common translation multiplies all residues by (2^{-t}); inversion reflects each signed phase without exchanging its lane. These operations preserve the covers. The 19-guard closure yields 3,840 classes on each of three supports, and the 18-guard closure yields 3,840 on its one support. The least positive representatives within these closures are respectively
```
19 guards: 1820714629326477449985006999369482359159033268681333
18 guards: 585349781631944012131296666267532362517
```
These are finite-family minima, not unrestricted minima. The second agrees with the [ordinary signed-dihedral scan](https://github.com/eliottcassidy2000/math/blob/9dc1d36440f667a7e5182d2b6a2812ea84fde625/research/brier240-dihedral-closure-and-exact-coefficient-height.md); adding the allowable local flips doubles that family without lowering the minimum.

## Replay

Run the first part of [the fixed-base replay](https://github.com/eliottcassidy2000/math/blob/38fa2ed7d7ba18f46363f742c69eea85ea4b6b20/research/brier240-fixed-template-global-nineteen-guard-optimum.md) to obtain R, then append:
```js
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

function least(S){
 let best=null;
 for(const {P,Z} of S.support.values()){
  let M=2n; const axes=[];
  for(const j of P){
   const p=BigInt(j);let a=M%p,b=p,u=1n,v=0n;
   while(b){const q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}
   axes.push([p,u,M]);M*=p;
  }
  for(const [k,meta] of Z){
   let x=1n;for(const [i,[p,u,m]] of axes.entries()){const b=BigInt(k.split(",")[i]);x+=m*(((b-x)*u%p+p)%p);}
   if(best===null||x<best.x)best={x,M,meta};
  }
 }
 return best;
}

if(one.classes!==3840||two.classes!==11520||one.bad||two.bad)throw Error("collision or orbit count");
const p=[least(one),least(two)].map(z=>[String(z.x),String(z.M)]);
if(p[0][0]!=="585349781631944012131296666267532362517"||
 p[1][0]!=="1820714629326477449985006999369482359159033268681333")throw Error(p);
```


## Stronger statement on the multiplicative rays

Across both complete closures above, **neither (k2^n-1) nor (k2^n+1) can be a prime power** for positive class members and (n\ge1). This extends the [base-template exclusion](https://github.com/eliottcassidy2000/math/blob/29b045f5838862471a6de98116e43bfccb7b8985/research/cauchy-brier240-19-prime-progressions-no-signed-prime-powers.md) to the sign lifts, translations and inversions. No such all-closure conclusion is made for the additive rays, where the local membership test has survivors.

Translation acts freely with order 240 and only reindexes the exponent on the multiplicative rays, giving 16 and 48 orbits. At a singly guarded phase the prime divisor (q) is the only candidate base. At every other guard (p) the residue would have to belong to the cyclic subgroup generated by (q\bmod p). For each fixed (p,q), start with (p-1), divide out prime factors while the corresponding power is 1, and obtain the exact order (d). In the cyclic group of units modulo (p), membership in this subgroup is equivalent to the single check (x^d=1\pmod p). We do not solve for an exponent. The original five small probes alone leave 136 multiplicative hypotheses in the 18-guard closure and 424 in the 19-guard closure; testing also the remaining guards eliminates all of them. The 4,480 and 13,568 counts below are singly guarded phase hypotheses before the probe test. The replay uses the five-probe mask also to record additive cases, where a zero survivor count is not asserted.

Append to the preceding replay:
```js
const test=[3,7,31,151,1321], FUL=(1n<<240n)-1n;
const mod=(x,p)=>(x%p+p)%p;
function primePowerScan(S){
 let orbits=0,single=0,addFailures=[],mulFailures=[],surviveA=[],surviveM=[];
 for(const {P,Z} of S.support.values()){
   const C=new Set, idx=test.map(p=>P.indexOf(p)); if(idx.includes(-1))throw Error("test set");
   const V=P.map(q=>{let a=1;return Array.from({length:240},()=>{let x=a;a=2*a%q;return x;});});
   const get=new Map;
   const fs=new Map,ord=new Map;
   function pow1(a,n,p){let r=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)r=r*a%p;return r;}
   function contains(q,p,x){
    const k=q+":"+p,b=BigInt(p);let n=ord.get(k);
    if(n===undefined){
     let f=fs.get(p);if(!f){let y=p-1;f=[];for(let i=2;i*i<=y;i++)if(y%i===0){f.push(i);while(y%i===0)y/=i;}if(y>1)f.push(y);fs.set(p,f);}
     n=b-1n;const a=BigInt(q)%b;
     for(const z of f){const d=BigInt(z);while(n%d===0n&&pow1(a,n/d,b)===1n)n/=d;}
     ord.set(k,n);
    }
    return pow1(x,n,b)===1n;
   }
   function fullCheck(r,jj,q,sig){
     for(const [j,p] of P.entries())if(p!==q&&!test.includes(p)){
      const b=BigInt(p),z=(BigInt(r[j])*BigInt(V[j][(240-jj)%240])*BigInt(sig)+b*b)%b;
      if(!contains(q,p,z))return false;
     }
     return true;
   }

   function masks(q,p){
    const key=q+":"+p;if(get.has(key))return get.get(key);
    const H=[1];for(let x=q%p;x!==1;x=(x*q)%p)H.push(x);
    const M=Array(p).fill(0n),c=idx[test.indexOf(p)];
    for(let t=0;t<240;t++)for(const a of H)M[a*V[c][t]%p]|=1n<<BigInt(t);
    get.set(key,M);return M;
   }
   for(const k of Z.keys()){
    if(C.has(k))continue;orbits++;
    const v=k.split(",").map(Number),w=v.slice();
    for(let t=0;t<240;t++){const h=w.join();if(!Z.has(h)||C.has(h))throw Error("orbit");C.add(h);
      for(let j=0;j<P.length;j++)w[j]=(w[j]+(w[j]&1)*P[j])/2;}
    for(let e=0;e<240;e++)for(const side of [-1,1]){
      const r=P.map((p,j)=>mod(v[j]+side*V[j][e],p));
      const owners=P.filter((_,j)=>r[j]===0);if(!owners.length)throw Error("cover");if(owners.length!==1)continue;
      const q=owners[0];single++;
      let mul=true;
      for(const [i,p] of test.entries())if(p!==q){
       const j=idx[i],z=r[j]*V[j][(240-e)%240]%p;
       if(!(masks(q,p)[z]&1n)){mul=false;break;}
      }
      if(mul){mulFailures.push([P,v,e,side,q]);if(fullCheck(r,e,q,1))surviveM.push([P,e,side,q]);}
      for(const sig of [-1,1]){
       let z=FUL;
       for(const [i,p] of test.entries())if(p!==q){z&=masks(q,p)[mod(sig*r[idx[i]],p)];if(!z)break;}
       if(z){addFailures.push([P,v,e,side,q,sig,z.toString(16)]);for(let t=0;t<240;t++)if((z>>BigInt(t))&1n)if(fullCheck(r,t,q,sig))surviveA.push([P,v,e,side,q,sig,t]);}
      }
    }
   }
 }
 return {orbits,single,addFailures:addFailures.length,mulFailures:mulFailures.length,surviveM:surviveM.length,types:surviveA.reduce((a,z)=>(a[z[3]+','+z[5]]=(a[z[3]+','+z[5]]??0)+1,a),{}),firstRelevant:surviveA.find(z=>z[3]!==1||z[5]!==-1)};
}
const PP=[primePowerScan(one),primePowerScan(two)];
if(PP[0].orbits!==16||PP[1].orbits!==48||PP[0].single!==4480||PP[1].single!==13568||PP.some(x=>x.surviveM))throw Error(PP);

```
