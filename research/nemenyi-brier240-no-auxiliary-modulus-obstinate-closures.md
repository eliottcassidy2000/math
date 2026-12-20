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
