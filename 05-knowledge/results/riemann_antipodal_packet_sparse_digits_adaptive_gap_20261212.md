# Sparse uniformizer reads beat a full clock prefix

December 12, 2026. Fix dyadic half-length d=16 and the 2,048 rotation classes of binary antipodal clocks. Count *directly selected* uniformizer digits of the normalized packet, not a contiguous prefix and not a compression performed after reading it. This separates three budgets:

| Reading mode | Exact worst-case number of bits |
|---|---:|
| One exponent-3 or exponent-5 packet, fixed digit positions | **12** |
| One of those packets, adaptively chosen positions | **11** |
| Both packets available, fixed positions across the two | **11** |

The adaptive and mixed banks attain the information lower bound. The mixed bank also attains [Gauss's depth-21 bound](https://github.com/eliottcassidy2000/math/commit/d67cb42496b4bf7961fb5fca46c2893e0ff852cb) while reading *eleven* bits, not both full 21-digit prefixes. Concretely, read zero-indexed digits **6,8,10,12,13,14,16,17,18,20** from exponent 3, and **16** from exponent 5. The pair is injective. Even both full prefixes through digit 19 leave only 1,024 signatures. This measures accessible digits in an indexed register; a streaming reader that must traverse skipped digits pays the depth instead.

## One packet: fixed versus adaptive

The fixed 12-digit banks are
```
a=3: 6,8,10,12,13,15,16,17,18,20,24,25
a=5: 4,7,8,10,12,13,14,16,17,22,23,25
```
The lower bound tests all 32 available mod-4 digit positions, not just a prefix. Each literal pair of unequal packets supplies its XOR support; a separating bank must hit every such support. The replay exhibits unsatisfiable subfamilies of just 24 and 38 supports for an 11-position budget, respectively. It verifies every packet in those subfamilies is physically attained. In the search, branch on which bit of an unhit support is selected first, forbidding previously tried bits in subsequent branches. This covers every bank.

For the adaptive upper bound, recursively choose a digit dividing the current list into equal halves. A first split exists at digit 6 for exponent 3 and digit 4 for exponent 5. The replay constructs a complete binary tree of depth 11 in each case and walks every physical packet down it. This places no cost on unqueried lower digits.

## All contiguous exponents at this scale

Every exponent admitting full mod-4 recovery at d=16 (a=3 or 5 modulo 8) needs exactly 26 digits in a contiguous prefix, extending [Euler's checks of exponents 3 and 5](https://github.com/eliottcassidy2000/math/commit/6c259ed7ea54693db9122b0e82a0077a73e30a16). Nevertheless for a uniform rotation class the mean stopping time of an ordinary prefix reader is lower for the 5 class: exponent 3 modulo 8 isolates 1,024 classes at depth 25 and 1,024 at depth 26, for mean 25.5. Exponent 5 modulo 8 isolates 1,024 at depth 21, 512 at 23, 256 at 25, and 256 at 26, for mean 22.625.

There is an exact symmetry at every dyadic d: **a and a⁻¹ modulo 2d induce identical prefix-equivalence partitions**, though this does not identify individual digit queries. Write τ_a(ζ)=ζ^(−a) and F_a(A)=A^a τ_a(A). For b=a⁻¹, modulo 4,
```
F_b(A) = τ_b(F_a(A))^b.
```
Indeed τ_bτ_a is the identity and the mod-4 unit group has exponent dividing 2d. The latter follows by expanding (1+πu)^(2d): the middle term at index d has valuation at least 2d, all other interior terms have binomial coefficient divisible by four, and the last term starts at valuation 2d. An automorphism preserves π-valuation, and raising two units to an odd power preserves the valuation of their difference (the geometric-sum quotient is odd). This proves equality of the partitions. The repetition between other exponent classes in the displayed census is finite evidence, not claimed in general.

## Three archive draws

- [Progressive tournament bitplanes](https://github.com/eliottcassidy2000/math/commit/4bc03137c5c84fd4aaecd60bdb99add4bead1a9b): an encoding's ordered output and the bits a reader actually needs are different questions.
- [Pentagon/heptagon runner dictionary](https://github.com/eliottcassidy2000/math/commit/66ef67461d4085e7785039a87ccb9af3c0bd5ce1): taking a symmetry quotient first avoids counting phase copies as distinct objects. The packet census quotients rotation, not reflection.
- [Totient-weighted Farey cut](https://github.com/eliottcassidy2000/math/commit/abe75417c85f503fb5bbcb0ddc6f5031d86e5c74): separating the prime-side ledger from the additive cut suggests treating the two packet registers separately until the final digit selection.

## Replay (Node.js)

```js
function census(d){
 const n=2*d,one=[1,...Array(d-1).fill(0)],M=(1<<d)-1;
 function mul(a,b){const c=Array(d).fill(0);for(let i=0;i<d;i++)if(a[i])for(let j=0;j<d;j++)c[(i+j)%d]+=(i+j>=d?-1:1)*a[i]*b[j];return c.map(x=>x&3);}
 function tau(a,k){const t=Array(d).fill(0);a.forEach((v,i)=>{const j=(n-k*i%n)%n;t[j%d]=j>=d?-v:v;});return t;}
 function pow(a,k){let u=one;for(;k;k>>=1,a=mul(a,a))if(k&1)u=mul(u,a);return u;}
 function digits(c){let s="";for(let i=0;i<n;i++){
  const v=c.reduce((a,b)=>a+b,0),b=v&1;s+=b;
  let x=c[0]-b-(v-b)/2;const t=[x&3];for(let j=1;j<d;j++){x+=c[j];t[j]=x&3;}c=t;
 }return s;}
 const seen=new Uint8Array(M+1),A=[];
 for(let u=0;u<=M;u++)if(!seen[u]){
  let v=u;do{seen[v]=1;v=((v<<1)&M)|((v>>(d-1))^1);}while(v!==u);
  const s=Array.from({length:d},(_,i)=>1-2*((u>>i)&1));
  A.push([u,s.map((x,i)=>(x-(i?s[i-1]:-s[d-1]))/2)]);
 }
 const tables=[];
 for(let k=1;k<n;k+=2){
  const G=A.map(([u,a])=>[digits(mul(pow(a,k),tau(a,k))),u]).sort((a,b)=>a[0].localeCompare(b[0]));
  let top=-1,ex=[],dup=0,isolations=0;const h=Array(n+1).fill(0);
  let last=-1;
  for(let i=0;i<G.length;i++){
   let m=-1;if(i+1<G.length){m=0;while(m<n&&G[i][0][m]===G[i+1][0][m])m++;}
   if(m===n)dup++;
   if(m>top){top=m;ex=[G[i][1],G[i+1][1]];}
   const v=Math.max(last,m)+1;if(v<=n)h[v]++;isolations+=v;last=m;
  }
  tables.push({values:G,k,read:top+1,ex,dup,mean:isolations/A.length,h,G:G.length});
 }
 return tables;
}
function adapt(A){
 const memo=new Map();let visited=0;
 function go(I){
   if(I.length===1)return -1;
   const k=I.join(",");if(memo.has(k))return memo.get(k);
   visited++;
   for(let j=0;j<32;j++){
    const L=I.filter(i=>!((A[i]>>>j)&1));if(L.length*2!==I.length)continue;
    const H=I.filter(i=>(A[i]>>>j)&1);
    if(go(L)!==null&&go(H)!==null){memo.set(k,j);return j;}
   }
   memo.set(k,null);return null;
 }
 const root=go(A.map((_,i)=>i));let nodes=0;
 if(root!==null){
  for(let i=0;i<A.length;i++){
   let I=A.map((_,j)=>j),depth=0;
   while(I.length>1){const j=memo.get(I.join(","));if(j==null)throw Error("broken tree");I=I.filter(k=>((A[i]^A[k])>>>j&1)===0);depth++;nodes++;}
   if(I[0]!==i||depth!==Math.log2(A.length))throw Error("wrong decoder");
  }
 }
 return {root,visited,nodes};
}
const Q=census(16), rep=x=>[...x].reduce((z,b,i)=>(z|(+b<<i))>>>0,0);
const good=Q.filter(x=>x.dup===0).map(x=>x.k);
if(String(good)!=="3,5,11,13,19,21,27,29"||Q.some(x=>!x.dup&&x.read!==26))throw Error("single-packet depth");
const banks={3:[6,8,10,12,13,15,16,17,18,20,24,25],5:[4,7,8,10,12,13,14,16,17,22,23,25]};
const cores={"3":[["90a0001","480a0001"],["26aa6001","a4aa6001"],["289f9001","289fc001"],["2dcaf001","2dca5001"],["b963f001","b9633001"],["6be8c301","eae8c301"],["1b616301","1b686301"],["4b6e0f01","4b6e0301"],["9ac3a001","8ac9a001"],["4009001","1"],["53695001","436c5001"],["19a63001","1ba65001"],["5ba63001","1ba65001"],["5a62fc01","5a22cc01"],["7b370301","7b360001"],["3e1bc301","1e8bc301"],["c6946301","c69c6001"],["76023301","66020301"],["b51bf301","951df301"],["1037ff01","37fc01"],["118200c1","119400c1"],["b163f0c1","b963f001"],["c8abd3c1","c8e8d3c1"],["3ec40301","3ea80301"]],"5":[["1010001","1"],["dcc2a001","dcc2c001"],["8ea95001","9ea85001"],["442cc01","4420c01"],["a3a93c01","e3a83c01"],["b0b8bd01","b0b8b101"],["fd7ae3c1","fd38e3c1"],["49b8dfc1","49b8efc1"],["4006dfc1","4014dfc1"],["7cd68b51","78d48b51"],["d9936001","c993c001"],["cf6f8d01","ce6fac01"],["def81d01","dee89c01"],["8b4892c1","8f8892c1"],["b22032c1","a82032c1"],["bb3232c1","9d3232c1"],["9a22f2c1","1022f2c1"],["658183c1","65818101"],["4d025991","4d061891"],["23f5991","22f4891"],["77749591","77701491"],["23d99591","23998491"],["44500001","1"],["25520001","d020001"],["c49e32c1","c59a62c1"],["9ffa1891","9fd28891"],["aed86651","ae586ec1"],["7b204751","73280651"],["75432751","774b6651"],["ee68f001","ee3c6001"],["8446b101","81422101"],["510c02c1","59a002c1"],["f2e6a2c1","f04aa2c1"],["b5a07891","b4882891"],["f69d0a51","369d0ec1"],["2090aa51","98a2c1"],["82122751","c2122d01"],["797bb751","597bb101"]]};
function hit(C,k,F=0){
 if(!C.length)return true;if(!k)return false;
 let B=0,mi=33;
 for(const p of C){const q=(p&~F)>>>0;if(!q)return false;
  let h=0;for(let x=q;x;x=(x&(x-1))>>>0)h++;
  if(h<mi){mi=h;B=q;}
 }
 for(let x=B;x;x=(x&(x-1))>>>0){const b=(x&-x)>>>0;
  if(hit(C.filter(v=>!(v&b)),k-1,F))return true;
  F|=b;
 }return false;
}
const MapByExponent=new Map();
for(const k of [3,5]){
 const tab=Q.find(x=>x.k===k),A=tab.values.map(([s])=>rep(s)),S=new Set(A);
 const mm=banks[k].reduce((b,z)=>b|(1<<z),0);
 if(new Set(A.map(v=>v&mm)).size!==2048)throw Error("fixed bank");
 const diff=cores[k].map(P=>{const [a,b]=P.map(x=>parseInt(x,16));if(!S.has(a)||!S.has(b)||a===b)throw Error("bad witness");return (a^b)>>>0;});
 if(hit(diff,11))throw Error("sparse lower bound");
 const dt=adapt(A);if(dt.nodes!==22528)throw Error("decision tree");
 MapByExponent.set(k,new Map(tab.values.map(([s,u])=>[u,rep(s)])));
 console.log({k,mean:tab.mean,core:diff.length,...dt});
}
const A3=MapByExponent.get(3),A5=MapByExponent.get(5), pairs=[...A3].map(([u,v])=>[v,A5.get(u)]);
const ten=[6,8,10,12,13,14,16,17,18,20].reduce((b,j)=>b|(1<<j),0);
if(new Set(pairs.map(([v,w])=>(v&ten)+":"+(w&(1<<16)))).size!==2048)throw Error("mixed bank");
const joint=r=>new Set(pairs.map(([v,w])=>(v&((1<<r)-1))+":"+(w&((1<<r)-1)))).size;
if(joint(20)!==1024||joint(21)!==2048)throw Error("joint depth");
console.log({mixedDigits:11,joint20:joint(20),joint21:joint(21)});
```
