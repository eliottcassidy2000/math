# Three rival tapes determine the full fixed interior erasure staircase

On the same [100-panel interior gap fixture](https://github.com/eliottcassidy2000/math/blob/3f525a72791960e6b2db6cd7d06f4011a81ccea8/research/fermat-gilbreath-hundred-panels-interior-composite-marks.md), the exact fixed physical site counts for erasure budgets 0,1,2,3 are **10,20,31,42**. Four erasures defeat *every* bank and every adaptive policy, even with all positive prime divisors supplied at each available site. At the 31-site minimum the sharp largest necessary divisor is **59**; at the 42-site minimum it is **73**. This concerns strict named interior marks, not the separate prime-anchor model, and is a finite certificate only.

## Lower bounds from three terminal cuts

Order rivals in each panel by the [pinned census and replay](https://github.com/eliottcassidy2000/math/blob/a280a4063f9d06ec98b4745fbea7f3da12324ba5/research/hardy-gilbreath-interior-gap-marks-one-erasure.md). In the panel ending at 435817, the zero-based rivals 18,17,22 have exactly these solo rejection sets using full receipts:

    X = {435591,435643,435735,435737}
    Y = {435581,435643,435705,435765,435767}
    Z = {435681,435685,435687,435689,435693,435695,435699,435701,435705,435707}.

For each rival, **all sites outside its set jointly pass**. The replay tests this with all shared-prime phase constraints, not just individual tests. Erasing X therefore defeats the first rival whatever other reports are obtained, even with feedback.

For erasure budget e every fixed bank needs at least e+1 sites in each set. X and Z are disjoint, X∩Y={435643}, Y∩Z={435705}, and no site belongs to all three. Therefore at least 3(e+1)−2=3e+1 sites are required in the overlap. At equality both shared sites are forced, and the remaining choices are exactly e from X minus its shared site, e−1 from Y minus both, and e from Z minus its shared site. For e=1,2,3 this leaves just 27,324,252 banks to check. Of those, exactly 2,31,12 pass all erasures when given full factor lists. The first row e=0 is Fermat's two-site overlap result, not an equality case of this lower bound.

Each of the eight isolated panels needs e+1 sites, and at this count each site must succeed alone. This gives the global 20,31,42, including an independent lower bound for [Gauss's two-erasure result](https://github.com/eliottcassidy2000/math/blob/8906291de1e35016f2f8c6694edda6b4a25985f9/research/gauss-gilbreath-interior-marks-two-erased-sites.md) without searching larger cliques of successful subsets. The structural analogy is a three-terminal cut: counting physical capacity before assigning arithmetic labels is what makes the lower bound small.

## Factor ceilings and witness

For e=2 the overlap minimum is 47, with the unique attaining 7-set

    435643,435689,435693,435705,435735,435737,435765.

The panel ending at 1302017 instead determines the global floor 59: below 59 only two sites work singly. For e=3 the overlap minimum is 73 and all twelve minimum-site overlap banks work at that ceiling. One is

    435581,435591,435643,435681,435689,435693,435705,435735,435737,435765.

The isolated ceiling is again 59. In terminal-prime order, skipping the overlap, four suitable singleton sites per component are:
    
    185547 185549 185553 185559
    360799 360801 360813 360815
    407373 407375 407379 407381
    790275 790281 790287 790285
    1053613 1053615 1053327 1053349
    1240267 1240269 1240507 1240509
    1301953 1301955 1301481 1301599
    1446705 1446711 1446717 1446723

At each site retain all positive prime factors through 59 for these isolated witnesses, and through the stated ceiling in the overlap. Using the first three entries per row also witnesses e=2. These are divisor magnitude ceilings, not optimal receipt counts.

## Replay extension

Append this block after the previous one-erasure replay (it supplies O, A, P, all, variant and extra). The equality search uses the exact retained-report union masks, including all pair phase conflicts.

```js
const cuts=[
 [18,[435591,435643,435735,435737]],
 [17,[435581,435643,435705,435765,435767]],
 [22,[435681,435685,435687,435689,435693,435695,435699,435701,435705,435707]]
];
for(const [j,list] of cuts){
 const bit=1n<<BigInt(j);
 const V=A.map(z=>variant(z,[3],z.qs));
 const bad=A.filter((z,i)=>V[i].mask&bit).map(z=>z.x);
 if(String(bad)!==String(list))throw Error("cut");
 for(let i=0;i<A.length;i++)for(let k=i+1;k<A.length;k++)
  if(!list.includes(A[i].x)&&!list.includes(A[k].x)&&(extra(V[i],V[k])&bit))throw Error("phase outside cut");
}
function* sub(A,k,s=0,L=[]){
 if(!k){yield L.slice();return;}
 for(let i=s;i<=A.length-k;i++){L.push(A[i]);yield* sub(A,k-1,i+1,L);L.pop();}
}
const X=cuts[0][1].filter(x=>x!==435643),Y=cuts[1][1].filter(x=>x!==435643&&x!==435705),
 Z=cuts[2][1].filter(x=>x!==435705);
function scan(e,cap){
 const V=A.map(z=>variant(z,P,z.qs.filter(q=>q<=cap)));
 const E=V.map((v,i)=>V.map((w,j)=>j>i?extra(v,w):0n));
 let count=0,tried=0,first;
 for(const x of sub(X,e))for(const y of sub(Y,e-1))for(const z of sub(Z,e)){
  const B=[435643,435705,...x,...y,...z].sort((a,b)=>a-b),L=B.map(x=>A.findIndex(z=>z.x===x));
  tried++;
  let yes=true;
  for(const T of sub(L,L.length-e)){
   let bits=0n;
   for(let i=0;i<T.length;i++){bits|=V[T[i]].mask;for(let j=i+1;j<T.length;j++)bits|=E[T[i]][T[j]];}
   if(bits!==all){yes=false;break;}
  }
  if(yes){count++;first??=B;}
 }
 return {count,tried,first};
}
if([1,2,3].map(e=>scan(e,Infinity).count).join()!=="2,31,12" ||
   [1,2,3].map(e=>scan(e,Infinity).tried).join()!=="27,324,252" ||
   scan(2,46).count||scan(2,47).count!==1||scan(3,72).count||scan(3,73).count!==12)
 throw Error("overlap bounds");
for(const e of [2,3]){
 const at59=[],at58=[];
 for(let a=0;a<G.length;a++)if(!P.includes(a)){
  const all=(1n<<BigInt(G[a].C.length))-1n;
  for(const [p,L] of [[58,at58],[59,at59]])L.push(O[a].filter(z=>
   variant({...z,idx:{[a]:z.i}},[a],z.qs.filter(q=>q<=p)).mask===all).length);
 }
 if(at59.some(v=>v<e+1)||at58[6]!==2)throw Error("isolated ceilings");
}
```
