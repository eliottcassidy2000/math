# Nine displaced products give sharp two-error repair in the unchanged square

Keep the [fourteen T=1373 minus reads](https://github.com/eliottcassidy2000/math/blob/bd555e9a396179bd98dc65de32197da9aa2bdcb4/research/collatz-moving-ratio-square-divisor-targets.md) and the square of side 17917453517. **Nine** fresh physical products suffice to distinguish all twenty named tables after two adversarial bit errors. Nine is optimal among fixed banks of additional distinct products in this square. This closes the displaced gap between [Euclid's lower bound](https://github.com/eliottcassidy2000/abstract-structures/blob/a09fd29d15ba249437ddf1cb0f8580ee65ab2ac4/abstract-concepts/collatz-reserve-triangle-exact-product-floor-and-nine-read-repair-bound.md) and [Weil's ten centered reads on the full square](https://github.com/eliottcassidy2000/math/blob/1fa43cdd748d2f5a295408cc233eef000e8a9161/research/weil-collatz-two-lie-nine-centered-physical-reads.md). No reserve triangle is pinned, nor is this a bound for adaptive reads or Collatz descent.

Each named twin pair already has distance three, and the first nine twins together need 18 new distinctions. On all positive integer products through the square limit, all twin masks distinguish at most two of those nine. The key is **not** that a displaced read can distinguish only two twins overall. Two of the queries below each distinguish three: their extra distinction is the tenth twin, at the 4032 and 7488 boundary strips. These two reads supply precisely the two otherwise missing distinctions. The nine base-twin edges form two cycles (one triangle and one hexagon) on the first nine twin labels, so every one of those labels is touched twice. The cross-pair constraints are independently checked, giving minimum distance exactly five on all 190 pairs.

The twin with coefficient 129 gets two fresh shared reads from the 3612 and 7611 boundary strips, both within the original phase cap of 7708. All nine pairs below are literal; the products were found by first matching quotient words and then finding factors, but the replay does not trust the factor search.

## Exact replay

Append to the JS replay in the linked fourteen-read construction (which defines `P,M,U`). Twin pair i is tables i and i+10, indexed from zero. Interval traversal tests the entire square via jumps to the next multiple of a named modulus. With N=vU, the largest added ceiling label `ceil(4P/N)` is 7611.

```js
{
 const pairs=[["16533308046","17394824655"],["10424440310","13092816634"],["12705512990","16493990936"],["11572287599","15960631465"],["11309159497","16986867672"],["16516891523","17258834099"],["13758627063","15665436797"],["15828294610","17875977587"],["9791031852","15560736583"]];
 const add=pairs.map(([a,b])=>{a=BigInt(a);b=BigInt(b);
   if(a<1n||b<1n||a>U||b>U)throw Error("square");
   return a*b;
 });
 if(new Set([...P,...add]).size!==23)throw Error("reuse");
 if(add.some(p=>4n*p>7611n*v*U))throw Error("phase label");
 const twin=(p,i)=>Number((p/M[i]^p/M[i+10])&1n);
 for(let i=0;i<10;i++){
   if(P.reduce((d,p)=>d+twin(p,i),0)!==3)throw Error("original twins");
   if(add.reduce((d,p)=>d+twin(p,i),0)!==2)throw Error("repair twins");
 }
 let D=Infinity;
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)
   D=Math.min(D,[...P,...add].reduce((d,p)=>d+Number((p/M[i]^p/M[j])&1n),0));
 if(D!==5)throw Error("full table distance");
 let intervals=0;
 for(let p=1n;p<=U*U;){
   if(Array.from({length:9},(_,i)=>twin(p,i)).reduce((a,b)=>a+b,0)>2)throw Error("budget");
   p=M.reduce((next,d)=>{const t=(p/d+1n)*d;return t<next?t:next;},U*U+1n);
   intervals++;
 }
 if(intervals!==1671)throw Error("whole square");
}
```

## Exact highest-product floor among nine-read repairs

The least possible maximum new product is **287593994427270674130**. That is a product-size floor, not a square-side optimum. The first attainable virtual threshold is 287593994427270674121. The nine integers starting there cannot factor inside the square; the next one is the first pair above.

The lower sweep allows every integer product, ignores multiplicities, and branches on an unmet twin. This is complete: nine reads must each serve exactly two of the first nine twins, and every still-unmet twin must occur in some remaining read. Cross-pair deficits are checked separately. The finite gap between the two floors is then checked by recursive Lucas primality certificates and exhaustive divisor enumeration. The largest ceiling phase label 7611 used above is a normalized product label, not a claim that it lies in a window restricted to centers divisible by four.

Append the following to the same original replay.
```js
{
 const E=[];for(let i=0;i<20;i++)for(let j=0;j<i;j++){let d=P.reduce((s,p)=>s+Number((p/M[i]^p/M[j])&1n),0);if(d<5)E.push([i,j,5-d]);}
 const A=287593994427270674121n;
 function feasible(cap){
   const G=new Map;for(let p=1n;p<=cap;){
     const b=M.map(d=>Number(p/d&1n));
     const I=Array.from({length:9},(_,i)=>i).filter(i=>b[i]!==b[i+10]);
     if(I.length===2)G.set(b.join(""),[I,E.flatMap(([i,j],k)=>b[i]!==b[j]?[k]:[])]);
     p=M.reduce((m,d)=>{const z=(p/d+1n)*d;return z<m?z:m;},cap+1n);
   }
   const V=[...G.values()],N=Array(9).fill(2),R=E.map(e=>e[2]),J=N.map((_,i)=>V.filter(([I])=>I.includes(i))),seen=new Set;
   function f(k){
     if(k===9)return R.every(x=>x<=0);
     const key=N.join("")+":"+R.map(x=>Math.max(0,x)).join("");
     if(seen.has(key))return false;
     let B=null;
     for(let i=0;i<9;i++)if(N[i]){
       const W=J[i].filter(([I])=>I.every(j=>N[j]>0));
       if(B===null||W.length<B.length)B=W;
     }
     for(const [I,S] of B){
       for(const i of I)N[i]--;
       for(const i of S)R[i]--;
       if(f(k+1))return true;
       for(const i of I)N[i]++;
       for(const i of S)R[i]++;
     }
     seen.add(key);return false;
   }
   return f(0);
 }
 if(feasible(A-1n)||!feasible(A))throw Error("virtual floor");
 const F=[["3","3","11","59","49237115977961081"],["2","7","37","241","15287","150699129937"],["17","19","29","929791","33021283859"],["2","2","3","43","5113","8467","12874333609"],["5","5","5","613","1153","2657","1225147741"],["2","337","13807","15797","1956347381"],["3","89797","1067570907815297"],["2","2","2","2","1409","29082551","438648187"],["7","53","271","397","344371","20922787"]];
 const L={"1074691":["15",["2","3","3","5","11941"]],"1150867":["2",["2","3","3","17","3761"]],"1289711":["11",["2","5","128971"]],"15444941":["2",["2","2","5","7","110321"]],"20922787":["3",["2","3","3","3","3","3","43051"]],"29082551":["7",["2","5","5","7","83093"]],"101276297":["3",["2","2","2","11","1150867"]],"438648187":["2",["2","3","7867","9293"]],"1225147741":["2",["2","2","3","5","19","1074691"]],"1956347381":["3",["2","2","5","13","13","31","18671"]],"49237115977961081":["3",["2","2","2","5","13","61","1552241991739"]],"1552241991739":["3",["2","3","29","6917","1289711"]],"150699129937":["10",["2","2","2","2","3","31","101276297"]],"33021283859":["2",["2","1069","15444941"]],"12874333609":["17",["2","2","2","3","3","191","936179"]],"1067570907815297":["3",["2","2","2","2","2","2","2","23","47","7715446547"]],"7715446547":["2",["2","19","283","717449"]]};
 const memo=new Set, gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
 function power(a,b,n){let x=1n;for(;b;b>>=1n,a=a*a%n)if(b&1n)x=x*a%n;return x;}
 function prime(p){
   if(memo.has(p))return;
   if(p<1000000n){
     if(p<2n)throw Error("not prime");
     for(let q=2n;q*q<=p;q++)if(p%q===0n)throw Error("composite");
   }else{
     const [g0,fs]=L[p],g=BigInt(g0),qs=fs.map(BigInt);
     for(const q of qs)prime(q);
     if(qs.reduce((a,b)=>a*b,1n)!==p-1n||power(g,p-1n,p)!==1n||
          qs.some(q=>gcd(power(g,(p-1n)/q,p)-1n,p)!==1n))throw Error("Lucas");
   }
   memo.add(p);
 }
 F.forEach((row,i)=>{
   const p=A+BigInt(i),fs=row.map(BigInt);
   for(const q of fs)prime(q);
   if(fs.reduce((a,b)=>a*b,1n)!==p)throw Error("factor product");
   const D=[1n];
   for(const q of fs)D.push(...D.map(d=>d*q).filter(d=>d<=U));
   if(D.some(d=>p/d<=U))throw Error("factor in square");
 });
 if(16533308046n*17394824655n!==A+9n)throw Error("attaining product");
}
```

## Fixing the labelled triangle-plus-hexagon increases the displacement

Fix the *labelled* first-nine twin graph in the displayed bank: triangle 0–1–3–0, hexagon 7–8–4–6–5–2–7. Relative to grid points kN for 1≤k≤1927, the exact maximum displacement required is **75573247780125934**, nearly double [Lagrange’s unrestricted radius](https://github.com/eliottcassidy2000/math/blob/3e1f5ea1bb6053266639ecb16718e3562feb29d1/research/collatz-two-error-exact-grid-displacement-radius.md) of 37786623890062949.

The mandatory edge (4,8), coefficients 94 and 59, occurs only on [209564616094290258633,209564616094290259340] as a projection onto the first nine twins. Everything in that interval closer to the right center 1387N is still farther away than 75573247780125934, even without factoring. On the left-center side, the first seven products do not factor in the square, as proved by the [Lucas and divisor certificates for the pinned stock](https://github.com/eliottcassidy2000/math/blob/6b69dca17e34ccc23a7b9b9682db718af911e769/research/collatz-pinned-xor-reserve-eight-displaced-reads.md#L67-L156). The eighth product 209564616094290258640 is 12705512990 × 16493990936 at the quoted displacement. The rest of the displayed bank lies closer to the grid. Thus changing the 7611 product alone cannot remove this cost; the binding strip for these labels is 5546. The result does not restrict other labelings of the same abstract cycles.

```js
{
 const N=v*U,T=[];
 for(let p=1n;p<=U*U;){
   const q=M.reduce((b,d)=>{const z=(p/d+1n)*d;return z<b?z:b;},U*U+1n);
   const I=Array.from({length:9},(_,i)=>i).filter(i=>(p/M[i]^p/M[i+10])&1n);
   if(I.join()==="4,8")T.push([p,q-1n]);p=q;
 }
 if(T.length!==1||T[0][0]!==209564616094290258633n||
     T[0][1]!==209564616094290259340n)throw Error("mandatory interval");
 const p0=12705512990n*16493990936n,R=p0-1386n*N;
 if(1387n*N-T[0][1]<=R||T[0][0]<1386n*N||R!==75573247780125934n)throw Error("side comparison");
 for(const z of [287593994427270674130n,136485285490908116540n,209564616094290258640n,184701017574628702535n,192107195857081080984n,285062290626636442777n,215534902668920237211n,282946239688792906070n,152355667524734641716n]){
   const a=z%N,b=N-a,w=a<b?a:b,k=a<b?z/N:z/N+1n;
   if(w>R||k<1n||k>1927n)throw Error("attaining radius");
 }
}
```
