# Exact physical radius of the four-part binding circuit

**Finite exact.** For the [rank-four additive circuit of binding word 76234](https://github.com/eliottcassidy2000/math/blob/c534f324bcbd8bf471347974763fc745fd1d2ff8/research/collatz-binding-word-first-nondegenerate-additive-arity-four.md), the least factorable grid radius is **18,893,311,945,031,255**, exactly **seven** above the relaxed minimum. The four summands are:

```
333903133 × 7638733694
5760649649 × 4220998317
1557670031 × 17174965931
15202164471 × 15390885658
```

They occupy phases 17,161,177,1548, sum to the binding product, and their four independent words XOR to its word. This improves the previous physical upper bound without changing arity.

## Lower bound: one box and one missing unit

At one unit below this radius, the integer grid intervals split at all table floor boundaries. The target splits two designated twin pairs and no single interval splits both; therefore choose a witness interval for each of the twin requirements before filling the two remaining phases. The only possible total phase is 1903. Testing XOR, rank and interval sum leaves exactly one unordered box. Intersect each interval with the range allowed by the other three; the widths drop to 13,13,13,9. This uses the [common integer lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-integer-lift-of-residue-paths.md), not separate phase or factorability summaries.

The first 1, 5, 1, and 6 values in the four resulting intervals cannot factor inside the square. Consequently their smallest possible sum after those exclusions is already **R+1**, so there is no need to factor all the remaining values or compare all their sums. Thirteen complete factorizations with elementary or Lucas prime certificates prove these exclusions. The replay is independent of probable-prime acceptance.

```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n];
const v=6144n*1373n+1n,U=2124n*v-895n,N=v*U,R=287593994427270674814n;
const d=18893311945031255n;
const mod=(x,p)=>(x%p+p)%p,lo=(x,y)=>x<y?x:y,hi=(x,y)=>x>y?x:y;
const M=a.map(x=>(x*N-mod(x*1229n-4n*1227n,6144n))/4n);M.push(...M.map(x=>x+12n));
const word=P=>M.reduce((w,m,i)=>w|(Number(P/m&1n)<<i),0);
const target=word(R), safe=d-1n;
const rank4=W=>{let X=[0];for(const w of W){if(X.includes(w))return false;X=X.concat(X.map(x=>x^w));}return true;};
const grid=[...Array(1928)].map(()=>[]),A=[],B=[];
for(let k=1;k<=1927;k++){
 const c=BigInt(k)*N;
 for(let l=c-safe,H=lo(c+safe,R-1n);l<=H;){
  const h=M.reduce((r,m)=>lo(r,(l/m+1n)*m-1n),H),w=word(l);
  const x={l,h,w,k};grid[k].push(x);
  const p=((w>>7)^(w>>17))&1,q=((w>>8)^(w>>18))&1;
  if(p&&q)throw Error("a common twin splitter");
  if(p)A.push(x);if(q)B.push(x);l=h+1n;
 }
}
const total=[];for(let k=4;k<=4*1927;k++)if(hi(R-BigInt(k)*N,BigInt(k)*N-R)<=4n*safe)total.push(k);
if(total.join()!=="1903"||A.length!==16||B.length!==42)throw Error("prefix");
const boxes=new Map();
for(const x of A)for(const y of B){
 const m=1903-x.k-y.k;
 for(let k=1;k<=m-k;k++)for(const z of grid[k]??[])for(const t of grid[m-k]??[]){
  const V=[x,y,z,t],W=V.map(x=>x.w);
  if(W.reduce((a,b)=>a^b)!==target||!rank4(W))continue;
  const l=V.reduce((z,x)=>z+x.l,0n),h=V.reduce((z,x)=>z+x.h,0n);
  if(l>R||h<R)continue;
  const box=V.sort((a,b)=>a.l<b.l?-1:1)
   .map(x=>[hi(x.l,R-h+x.h),lo(x.h,R-l+x.l),BigInt(x.k)]);
  boxes.set(box.map(x=>x.join()).join(";"),box);
 }
}
if(boxes.size!==1)throw Error("not one arithmetic box");
const box=[...boxes.values()][0];
const [F,C]=[{"2550597112579263303":[["3",1],["19",1],["53",1],["8123",1],["103938078841",1]],"24315692473255640727":[["3",1],["179",1],["9497",1],["4767886609543",1]],"24315692473255640728":[["2",3],["5753441",1],["528285865651",1]],"24315692473255640729":[["107",1],["337",1],["510677",1],["1320464303",1]],"24315692473255640730":[["2",1],["3",1],["5",1],["7",1],["13",1],["5527",1],["1611515661263",1]],"24315692473255640731":[["853",1],["28506087307450927",1]],"26752929714164713860":[["2",2],["3",3],["5",1],["49542462433638359",1]],"233974775127271056912":[["2",4],["3",3],["11",1],["49237115977961081",1]],"233974775127271056913":[["7691",1],["30421892488268243",1]],"233974775127271056914":[["2",1],["7",1],["1109",1],["1464836311",1],["10287749",1]],"233974775127271056915":[["3",1],["5",1],["79",1],["197447067617950259",1]],"233974775127271056916":[["2",2],["71",1],["823854841997433299",1]],"233974775127271056917":[["233974775127271056917",1]]},{"10639":[6,[["2",1],["3",3],["197",1]]],"18691":[3,[["2",1],["3",1],["5",1],["7",1],["89",1]]],"23011":[7,[["2",1],["3",1],["5",1],["13",1],["59",1]]],"25117":[5,[["2",2],["3",1],["7",1],["13",1],["23",1]]],"30839":[7,[["2",1],["17",1],["907",1]]],"78307":[2,[["2",1],["3",1],["31",1],["421",1]]],"127669":[2,[["2",2],["3",1],["10639",1]]],"128971":[2,[["2",1],["3",2],["5",1],["1433",1]]],"152441":[3,[["2",3],["5",1],["37",1],["103",1]]],"197293":[2,[["2",2],["3",1],["41",1],["401",1]]],"234457":[5,[["2",3],["3",1],["9769",1]]],"314159":[23,[["2",1],["13",1],["43",1],["281",1]]],"510677":[2,[["2",2],["127669",1]]],"1289711":[11,[["2",1],["5",1],["128971",1]]],"2571937":[5,[["2",5],["3",1],["73",1],["367",1]]],"5753441":[3,[["2",5],["5",1],["7",1],["11",1],["467",1]]],"10287749":[2,[["2",2],["2571937",1]]],"12864949":[2,[["2",2],["3",1],["647",1],["1657",1]]],"20747011":[3,[["2",1],["3",1],["5",1],["37",1],["18691",1]]],"23818369":[31,[["2",7],["3",1],["7",1],["8861",1]]],"33244751":[7,[["2",1],["5",3],["7",1],["11",2],["157",1]]],"66489503":[5,[["2",1],["33244751",1]]],"117396859":[2,[["2",1],["3",1],["19",1],["41",1],["25117",1]]],"866150657":[3,[["2",8],["7",2],["29",1],["2381",1]]],"1320464303":[5,[["2",1],["79",1],["271",1],["30839",1]]],"1464836311":[22,[["2",1],["3",2],["5",1],["7",1],["47",1],["61",1],["811",1]]],"1493784793":[5,[["2",3],["3",2],["20747011",1]]],"3521905771":[3,[["2",1],["3",1],["5",1],["117396859",1]]],"103938078841":[17,[["2",3],["3",1],["5",1],["866150657",1]]],"4767886609543":[3,[["2",1],["3",3],["7",2],["23011",1],["78307",1]]],"528285865651":[12,[["2",1],["3",1],["5",2],["3521905771",1]]],"1611515661263":[5,[["2",1],["13",1],["197293",1],["314159",1]]],"28506087307450927":[3,[["2",1],["3",2],["23818369",1],["66489503",1]]],"49542462433638359":[11,[["2",1],["17",1],["743",1],["152441",1],["12864949",1]]],"1552241991739":[3,[["2",1],["3",1],["29",1],["6917",1],["1289711",1]]],"49237115977961081":[3,[["2",3],["5",1],["13",1],["61",1],["1552241991739",1]]],"10935259701031":[6,[["2",1],["3",2],["5",1],["7",1],["101",1],["733",1],["234457",1]]],"30421892488268243":[2,[["2",1],["13",1],["107",1],["10935259701031",1]]],"5913005139493":[2,[["2",2],["3",1],["11",1],["29",1],["37",1],["73",1],["337",1],["1697",1]]],"98723533808975129":[3,[["2",3],["2087",1],["5913005139493",1]]],"197447067617950259":[2,[["2",1],["98723533808975129",1]]],"3665747882023":[6,[["2",1],["3",1],["409",1],["1493784793",1]]],"14662991528093":[2,[["2",2],["3665747882023",1]]],"823854841997433299":[2,[["2",1],["13",1],["2161",1],["14662991528093",1]]],"233974775127271056917":[2,[["2",2],["71",1],["823854841997433299",1]]]}];
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a;};
function pow(x,n,m){let a=1n;for(;n;n>>=1n){if(n&1n)a=a*x%m;x=x*x%m;}return a;}
const done=new Set();
function prime(p){
 if(done.has(p))return;
 if(p<10000n){
  if(p<2n)throw Error("not prime");
  for(let i=2n;i*i<=p;i++)if(p%i===0n)throw Error("composite");
 }else{
  const [w,Q]=C[String(p)];let prod=1n;const a=BigInt(w);
  for(const [s,e] of Q){const q=BigInt(s);prime(q);prod*=q**BigInt(e);
   if(gcd(pow(a,(p-1n)/q,p)-1n,p)!==1n)throw Error("Lucas factor");}
  if(prod!==p-1n||pow(a,p-1n,p)!==1n)throw Error("Lucas product");
 }
 done.add(p);
}
const offset=[1n,5n,1n,6n];let sum=0n;
for(let i=0;i<4;i++){
 const [l,h]=box[i];sum+=l+offset[i];if(l+offset[i]>h)throw Error("bounds");
 for(let n=l;n<l+offset[i];n++){
  let D=[1n],prod=1n;
  for(const [s,e] of F[String(n)]){const q=BigInt(s);prime(q);prod*=q**BigInt(e);
    D=D.flatMap(x=>Array.from({length:e+1},(_,j)=>x*q**BigInt(j)));}
  if(prod!==n||D.some(t=>t<=U&&n/t<=U))throw Error("box factors");
 }
}
if(sum!==R+1n)throw Error("minimal sum");
const witnesses=[[333903133n,7638733694n],[5760649649n,4220998317n],[1557670031n,17174965931n],[15202164471n,15390885658n]];
const P=witnesses.map(([a,b])=>{if(a>U||b>U||a<1n||b<1n)throw Error();return a*b;});
const W=P.map(word);
if(P.reduce((a,b)=>a+b)!==R||W.reduce((a,b)=>a^b)!==target||!rank4(W)||
 P.some((x,i)=>{const v=x-box[i][2]*N;return hi(v,-v)>d;}))throw Error("upper witness");
```

This certifies a four-read additive circuit on a fixed square, not the larger reserve-bank repair or Collatz descent.
