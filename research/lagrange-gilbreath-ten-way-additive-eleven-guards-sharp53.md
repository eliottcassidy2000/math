# Ten-way additive prime lift: eleven guards at sharp ceiling 53

[Euclid's free-phase lift](https://github.com/eliottcassidy2000/math/blob/81d9f1dff9a38c1558cf77a80d77b6dee69af86a/research/euclid-gilbreath-ten-way-sharp-free-guard-ceiling53.md) needs exactly ten guard primes at ceiling 53 when the roots can vary independently. Keeping the [original four-bit additive root geometry](https://github.com/eliottcassidy2000/math/blob/2c68808a7570184da72fdde1276019a514a5fbef/research/euclid-gilbreath-ten-way-single-parameter-prime-lift.md) does not increase that ceiling, but at that ceiling **all eleven guards** are necessary. This extends [the additive full-crown test](https://github.com/eliottcassidy2000/math/blob/bc1d1c9f2ecb505c38ec441e4aeb763aa9205d56/research/gauss-gilbreath-full-crown-eight-additive-guards-sharp47.md) to two histories times five core addresses, with a rectangle inside each five-way shore.

## Attaining phases

Read each row as the phases at core addresses 0,1,2,3,4 in history zero, then the common additive shift to history one. At every prime, phase(0)+phase(3)=phase(1)+phase(2), so the four-bit additive phase constraint holds. The address 4 uses its own independent bit.

```
p   phases at zero history    shift
13  10 10 10 10 10             0
17   5  8  5  8  5             0
19   2  2  2  2 12             0
23  12 12 12 12 16             0
29   3  3  3  3  3            14
31  30 30 26 26  1             0
37   9  9  9  9  9            17
41   2 36  2 36 22             0
43  26 11 26 11  9             0
47  36 36 36 36 36            17
53  23 23 23 23  3             0
```

The replay checks every retained even offset and every even hole. Odd offsets from an odd root are even. At primes up to 270 outside the guard menu, keep the original wheel phases and choose a common safe phase for the union of the retained offsets at each other prime. CRT yields one parameter progression with four additive shifts. Adding well-separated multiples of the common modulus to the four shifts leaves the local phases intact and makes all 270 forms distinct. A prime above 270 does not obstruct the family because it does not divide the progression scale and the 270 forms cannot fill its residues. Dickson would give all ten consecutive-prime blocks simultaneously; no actual occurrence is claimed.

## Exact lower bound at 53

Dropping a prime removes its ability to guard any of the fourteen unguarded wheel holes on each tape. For each branch separately and each remaining prime, collect its safe hole masks. A backward subset dynamic program says whether a suffix of the menu can cover a prescribed mask. Combine it with the forward set of reachable masks to remove every phase that takes part in no complete individual cover. This is a necessary filter only: it never removes a phase from a genuine joint certificate.

At any one remaining prime, test whether the surviving phase domains can satisfy the additive rectangle and the shared difference between histories. For each common shift, intersect the history-zero domains with shifted history-one domains. Test the four corners by choosing the first three, forcing the fourth, and require the fifth domain to be nonempty. The lower-bound certificates are:

```
removed    one prime at which the filtered domains cannot glue
13         17
17         43
19         17
23         already fails an individual-cover test
29         already fails an individual-cover test
31         17
37         17
41         17
43         17
47         already fails an individual-cover test
53         already fails an individual-cover test
```

Thus no ten-prime menu works. Feasibility is monotone in the menu here: any unused safe prime can be added at an envelope-safe common phase without damaging a certificate. The free-phase obstruction below 53 therefore also rules out every lower additive ceiling.

## Standalone exact replay

```js
const hist=["849291324","269493324"],core=["3534351513212","3534353313212","5312313353432","5334351513212","5334353313212"],codes=[3,1,4,2,0];
const T=hist.flatMap((h,j)=>core.map((w,i)=>{let s=0;return [8*j+codes[i],[0,...Array.from("2163"+h+w,g=>s+=2*+g)]];})).sort((a,b)=>a[0]-b[0]);
const V=Array.from({length:93},(_,i)=>2*i).filter(s=>[3,5,7,11].every(p=>(958+s)%p));
const holes=T.map(([,L])=>V.filter(s=>!L.includes(s)));
const P=[13,17,19,23,29,31,37,41,43,47,53];for(let i=0;i<10;i++)if(holes[i].length!==14)throw Error("holes");
const all=(1n<<140n)-1n;
const R=P.map(p=>T.map(([,L],b)=>Array.from({length:p},(_,r)=>L.some(s=>(r+s)%p===0)?null:holes[b].reduce((z,s,j)=>(r+s)%p===0?z|1n<<BigInt(14*b+j):z,0n))));
function filter(menu){
const X=R.map(A=>A.map(B=>B.slice()));
for(let b=0;b<10;b++){
const M=16383,shift=BigInt(14*b);
const G=P.map((p,i)=>menu.includes(i)?[...new Set(R[i][b].filter(v=>v!==null).map(v=>Number(v>>shift)))]:[0]);
const n=P.length,can=Array(n+1);can[n]=new Uint8Array(16384);can[n][0]=1;
for(let i=n-1;i>=0;i--){can[i]=new Uint8Array(16384);for(let m=0;m<=M;m++)can[i][m]=+G[i].some(v=>can[i+1][m&~v]);}
if(!can[0][M])return null;
let reach=[0];for(let i=0;i<n;i++){
 const active=new Set(G[i].filter(v=>reach.some(m=>can[i+1][M&~(m|v)])));
 if(menu.includes(i))X[i][b]=X[i][b].map(v=>v!==null&&active.has(Number(v>>shift))?v:null);
 reach=[...new Set(reach.flatMap(m=>[...active].map(v=>m|v)))].filter(m=>can[i+1][M&~m]);
}}
return X;
}
const witness=[[10,10,10,10,10,0],[5,8,5,8,5,0],[2,2,2,2,12,0],[12,12,12,12,16,0],[3,3,3,3,3,14],[30,30,26,26,1,0],[9,9,9,9,9,17],[2,36,2,36,22,0],[26,11,26,11,9,0],[36,36,36,36,36,17],[23,23,23,23,3,0]];
function canGlue(p,RR){
 for(let h=0;h<p;h++){
  const S=RR.slice(0,5).map((row,b)=>row.map((v,r)=>v!==null&&RR[b+5][(r+h)%p]!==null));
  if(!S[4].some(Boolean))continue;
  for(let a=0;a<p;a++)if(S[0][a])for(let b=0;b<p;b++)if(S[1][b])
   for(let c=0;c<p;c++)if(S[2][c]&&S[3][(b+c-a+p)%p])return true;
 }
 return false;
}
let blocked=[];
for(let i=0;i<P.length;i++){
 const menu=P.map((_,j)=>j).filter(j=>i!==j),X=filter(menu);
 const reject=X?menu.filter(j=>!canGlue(P[j],X[j])).map(j=>P[j]):null;
 if(reject&&!reject.length)throw Error("unclosed removal "+P[i]);
 blocked.push([P[i],reject]);
}
const mod=(a,p)=>(a%p+p)%p;
const U=[...new Set(T.flatMap(([,L])=>L))],primes=Array.from({length:269},(_,i)=>i+2)
 .filter(p=>Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q));
for(let [b,L] of T){
 const phase=p=>{
  if(p===2)return 1;
  if(p<=11)return 958%p;
  const j=P.indexOf(p);if(j<0)return Array.from({length:p},(_,r)=>r).find(r=>U.every(s=>(s+r)%p));
  const [a,x,y,xy,z,h]=witness[j];if(mod(a+xy-x-y,p))throw Error("rectangle");
  return mod([a,x,y,xy,z][b%8]+(b>=8?h:0),p);
 };
 for(let p of primes)if(phase(p)===undefined||L.some(s=>!( (s+phase(p))%p)))throw Error("unsafe "+b+" "+p);
 for(let s of V)if(!L.includes(s)&&P.every(p=>(s+phase(p))%p))throw Error("unguarded "+b+" "+s);
}
console.log(blocked);

```
