# A certified consecutive six-gap cap-18 prefix

The [scan through 10^8](https://github.com/eliottcassidy2000/math/blob/d3aef8642347298e7fa2b15337c7a84cebc7c28c/research/weil-gilbreath-cap-eighteen-consecutive-prime-prefix.md) saw no sixth translated gap. The [sixth-gap-only CRT result](https://github.com/eliottcassidy2000/math/blob/698fc6d7af3f2507e29af547c4ac7d20afe9d970/research/gilbreath-sixth-gap-sharp-divisor-cutoffs.md) cleared that one gap without proving the endpoints prime. Clearing all six together and searching the progression gives a genuine consecutive-prime witness.

Start at
```
10631982430090714327513
```
The next six primes are at offsets **6, 16, 36, 58, 64, 106**. Thus the consecutive gaps are **6,10,20,22,6,42**, exactly the six-gap prefix for a=3. All seven primalities have complete recursive Lucas certificates below, and every skipped integer has a named divisor. No prime-tuples conjecture is assumed for this example. This realizes a finite prefix only, not the reflected infinite core or a counterexample to Gilbreath.

## Joint cover prices

The least cap on the largest prescribed odd divisor, when clearing all six gaps at once and not touching any of their seven endpoints, is **43 for a=3** and **53 for a=6**. The original separate sixth-gap caps were 29 and 31; the same start must respect one residue per prime across every gap, so the certificates cannot just be added. For a=6 the offsets are 0,12,28,54,82,94,142. The a=6 joint cover proves a local CRT progression, not a prime realization.

For a=3, the exact search at cap 41 chooses an uncovered position, branches on its still-unused prime choices, and checks the maximum remaining capacity as a necessary bound. It exhausts the possibilities. For a=6, the integer weights in the replay give a shorter obstruction at cap 47: sum the maximum weight that any allowed residue of each prime can cover. This falls below the total weight of all interior even positions. CRT covers the odd positions by 2 and gives the listed upper certificates. The a=3 cover yields start residue 1695921099377383 modulo 13082761331670030; the witness is at progression index 812671. This is not claimed to be the earliest start outside this progression.

Both covers leave an admissible seven-tuple after substitution, since each assigned prime avoids all endpoint offsets, and no unassigned prime can be exhausted by seven marks (2, 3, 5, and 7 are assigned). Thus Dickson would also give infinitely many such consecutive six-gap packets for each translation, but that additional claim remains conditional.

## Exact replay

```js
const Covers=[
 [3,[[19,8],[3,2],[31,28],[17,3],[7,3],[13,5],[29,2],[5,2],[37,3],[41,4],[23,7],[11,1],[43,5]]],
 [6,[[3,2],[5,1],[7,4],[11,4],[13,8],[17,13],[19,14],[23,9],[29,13],[31,27],[37,10],[41,31],[43,22],[47,24],[53,40]]]
];
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53], B=[0,2,7,8,0,18];
function data(a,cap){
 const E=[0];for(const b of B)E.push(E.at(-1)+2*(a+b));
 const X=Array.from({length:E.at(-1)/2},(_,i)=>2*i).filter(x=>!E.includes(x));
 const G=P.filter(p=>p<=cap).map(p=>Array.from({length:p},(_,r)=>r).filter(r=>E.every(x=>x%p!==r))
   .map(r=>X.reduce((s,x,i)=>x%p===r?s|(1n<<BigInt(i)):s,0n)));
 return {E,X,G};
}
for(const [a,C] of Covers){
 const {E,X}=data(a,53);
 if(C.some(([p,r])=>E.some(x=>x%p===r))||X.some(x=>!C.some(([p,r])=>x%p===r)))throw Error("cover");
}
{
 const {X,G}=data(3,41),rows=X.map((_,j)=>1n<<BigInt(j)),cols=G.map((_,i)=>1n<<BigInt(i));
 const slots=rows.map(r=>G.flatMap((O,i)=>O.filter(b=>b&r).map(b=>[i,b])));
 const pop=x=>{let c=0;for(;x;x&=x-1n)c++;return c;};
 const seen=new Set();
 function can(U,S){
  if(!U)return true;
  const k=[U,S].join();if(seen.has(k))return false;
  let c=0;for(let i=0;i<G.length;i++)if(!(S&cols[i]))c+=Math.max(...G[i].map(x=>pop(x&U)));
  if(c<pop(U))return false;
  let best=null;
  for(let i=0;i<rows.length;i++)if(U&rows[i]){
   const O=slots[i].filter(([j])=>!(S&cols[j]));
   if(!O.length)return false;if(!best||O.length<best.length)best=O;
  }
  best.sort((a,b)=>pop(b[1]&U)-pop(a[1]&U));
  for(const [i,b] of best)if(can(U&~b,S|cols[i]))return true;
  seen.add(k);return false;
 }
 if(can((1n<<BigInt(X.length))-1n,0n))throw Error("cap 41");
}
{
 const {X,G}=data(6,47),w=[0,25,0,0,52,0,15,20,0,44,92,0,45,0,43,0,7,134,47,0,0,90,0,139,0,116,99,0,137,36,4,138,161,0,0,115,0,161,0,143,118,0,6,0,141,100,0,0,117,0,111,77,0,69,119,15,114,0,0,28,95,0,0,23,0];
 if(w.length!==X.length)throw Error("weighted length");
 const count=b=>w.reduce((s,z,i)=>s+((b>>BigInt(i))&1n?z:0),0);
 if(G.reduce((s,O)=>s+Math.max(...O.map(count)),0)>=w.reduce((s,z)=>s+z,0))throw Error("cap 47");
}
const W=[["3","2",["2"]],["19","2",["2","3","3"]],["7","3",["2","3"]],["127","3",["2","3","3","7"]],["130303","3",["2","3","3","3","19","127"]],["781819","2",["2","3","130303"]],["5","2",["2","2"]],["271","6",["2","3","3","3","5"]],["197","2",["2","2","7","7"]],["3547","2",["2","3","3","197"]],["3844949","2",["2","2","271","3547"]],["17","3",["2","2","2","2"]],["13","2",["2","2","3"]],["79","3",["2","3","13"]],["34129","11",["2","2","2","2","3","3","3","79"]],["147369023","5",["2","17","127","34129"]],["10631982430090714327513","5",["2","2","2","3","781819","3844949","147369023"]],["43","3",["2","3","7"]],["37","2",["2","2","3","3"]],["5477","2",["2","2","37","37"]],["6553","10",["2","2","2","3","3","7","13"]],["104849","3",["2","2","2","2","6553"]],["29","2",["2","2","7"]],["59","2",["2","29"]],["1063","3",["2","3","3","59"]],["4253","2",["2","2","1063"]],["510361","13",["2","2","2","3","5","4253"]],["72346656341129","3",["2","2","2","13","13","104849","510361"]],["1584970547121454133","2",["2","2","5477","72346656341129"]],["3169941094242908267","2",["2","1584970547121454133"]],["10631982430090714327519","3",["2","3","13","43","3169941094242908267"]],["73","5",["2","2","2","3","3"]],["11","2",["2","5"]],["199","3",["2","3","3","11"]],["349","2",["2","2","3","29"]],["2003959","3",["2","3","3","11","29","349"]],["8015837","2",["2","2","2003959"]],["2551","6",["2","3","5","5","17"]],["61","2",["2","2","3","5"]],["3539","2",["2","29","61"]],["7079","7",["2","3539"]],["2853247583","5",["2","79","2551","7079"]],["18205449366593688917","2",["2","2","199","8015837","2853247583"]],["10631982430090714327529","3",["2","2","2","73","18205449366593688917"]],["31","3",["2","3","5"]],["373","2",["2","2","3","31"]],["2239","3",["2","3","373"]],["107473","5",["2","2","2","2","3","2239"]],["3869029","6",["2","2","3","3","107473"]],["154761161","3",["2","2","2","5","3869029"]],["101","2",["2","2","5","5"]],["809","3",["2","2","2","101"]],["10296953","5",["2","2","2","37","43","809"]],["453065933","2",["2","2","11","10296953"]],["5724941129389","2",["2","2","3","3","3","3","3","13","453065933"]],["10631982430090714327549","2",["2","2","3","154761161","5724941129389"]],["103","5",["2","3","17"]],["23","5",["2","11"]],["41","6",["2","2","2","5"]],["1723","3",["2","3","7","41"]],["72367","3",["2","3","7","1723"]],["289469","2",["2","2","72367"]],["71","7",["2","5","7"]],["4261","2",["2","2","3","5","71"]],["843679","3",["2","3","3","11","4261"]],["641196041","3",["2","2","2","5","19","843679"]],["794024079917155663","6",["2","3","23","31","289469","641196041"]],["10631982430090714327571","2",["2","5","13","103","794024079917155663"]],["17961961","11",["2","2","2","3","5","43","59","59"]],["191","19",["2","5","19"]],["21011","2",["2","5","11","191"]],["173","2",["2","2","43"]],["1039","3",["2","3","173"]],["112213","2",["2","2","3","3","3","1039"]],["73989571838027","5",["2","13","17","71","21011","112213"]],["10631982430090714327577","3",["2","2","2","17961961","73989571838027"]],["541","2",["2","2","3","3","3","5"]],["2179","7",["2","3","3","11","11"]],["4049","3",["2","2","2","2","11","23"]],["3319","6",["2","3","7","79"]],["3657539","2",["2","19","29","3319"]],["29260313","3",["2","2","2","3657539"]],["10631982430090714327619","2",["2","17","541","2179","2239","4049","29260313"]]];
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function pow(a,k,n){let v=1n;for(;k;k>>=1n,a=a*a%n)if(k&1n)v=v*a%n;return v;}
const certified=new Set(["2"]);
for(const [nn,aa,F] of W){
 const n=BigInt(nn),a=BigInt(aa);
 if(F.some(q=>!certified.has(q))||F.reduce((p,q)=>p*BigInt(q),1n)!==n-1n||pow(a,n-1n,n)!==1n||
   new Set(F).size===0||F.some(q=>gcd(pow(a,(n-1n)/BigInt(q),n)-1n,n)!==1n))throw Error("Lucas certificate");
 certified.add(nn);
}
const x=10631982430090714327513n,pins=[0,6,16,36,58,64,106];
if(pins.some(d=>!certified.has(String(x+BigInt(d)))))throw Error("endpoint");
for(let d=1;d<106;d++)if(!pins.includes(d)){
 const n=x+BigInt(d),q=d%2?2:Covers[0][1].find(([p])=>n%BigInt(p)===0n)?.[0];
 if(!q||n<=BigInt(q)||n%BigInt(q)!==0n)throw Error("skipped integer");
}
```

The certificate succeeds by proving that the selected element has multiplicative order n−1 at each claimed prime n (using the already certified full factorization of n−1). This forces φ(n)≥n−1 and hence n prime. The composite check covers every integer strictly between the first and last marked primes.
