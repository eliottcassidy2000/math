# The seven coarse Gilbreath panels need no indexed residue values with the mod-15 wheel

Start with [Euclid's raw width-four bands](https://github.com/eliottcassidy2000/math/blob/7f72c7f75942c4daeaec77a77ff9ba319d38cca2/research/euclid-gilbreath-seven-panels-direct-indexed-mod-three-certificate.md) and [Parmenides's exact uniform-versus-planted separation](https://github.com/eliottcassidy2000/abstract-structures/blob/c844a1b6fad8d0ca2f7b6bb539e7a5078c928a16/abstract-concepts/gilbreath-residue-panels-planted-versus-uniform.md).

**No observed positional residues needed.** For these seven fixed panels, use only their width-four half-gap bands with parity, plus the universal fact that every underlying prime is greater than 5 and hence a unit modulo 15. Enumerate all eight possible starting residues freely; at each candidate half-gap g, update by 2g modulo 15 and reject a nonunit. Every surviving geometric tape has the same folded apex as the corresponding actual-prime panel. In particular the original 76 cone-start residues, any extra indexed residues, even the seven panel start residues, and all exact endpoint spans can be removed. This does not replace a supplied residue with a different supplied residue: it uses only the known nondivisibility common to all actual primes under consideration.

| Endpoint label (not verifier input) | Number of compatible (start-residue,tape) pairs | Apex |
|---|---:|---:|
|8933|99|0|
|8951|72|1|
|1446829|576|0|
|1446889|192|1|
|1446901|192|1|
|1552079|1728|0|
|1552121|1728|0|

Total 4,587 pairs. The five-digit and seven-digit labels are names only: the replay below takes only the smaller of each pair of allowable half-gaps, recovers the other by adding 2, and branches on every mod-15 unit. The apex is evaluated on the full tape by the ordinary absolute-difference rule, without a folded cap or a binary-lane assumption. This is uniform over the new finite wheel model, not merely a separation from the actual transcript. No assertion is made for arbitrary windows or Gilbreath's leading edge at 2.

## A weaker mod-5 sidecar needs just two sites

If instead keeping the 76 trusted starts in the older mod-3 model and giving the two unsettled panels their starting mod-5 alignment, one needn't run the full mod-5 wheel. The unique smallest additional bank of indexed mod-5 nonzero checks is **1,551,793 and 1,551,887**. Both checks are the same universal prime nondivisibility, evaluated at specified coordinates within each hypothetical tape. They are not queries of the actual residue value at those sites. In the two panels, enumerate the 268 bad tapes each in the older model. For each candidate, form the support of sites at which its reconstructed positions are divisible by 5. After discarding supersets, the union of the two families of supports is, suppressing the common prefix 1,550,000:
```
{1887,1943}, {1887,1919},
{1793,1883,1943}, {1793,1883,1919},
{1793,1883,1889,1961}, {1793,1883,1889,1967},
{1793,1911,1961}, {1793,1911,1967}.
```
No one site meets all these sets. Without 1887 a two-site bank must contain both 1943 and 1919 and misses the remaining supports; after choosing 1887 the other site must be 1793. This alternative uses the old trusted starts; the full-wheel certificate above does not.

## Exact replay: no exact gaps or observed residues

```js
const panels=[
  [8933,"2 2 2 2 1 2 1 1 6 1 2 1 1 2 9 2 10 2 6 1 5 1 1 5 6 1 2 10 1 13 1 2"],
  [8951,"2 2 1 2 1 1 6 1 2 1 1 2 9 2 10 2 6 1 5 1 1 5 6 1 2 10 1 13 1 2 2 5"],
  [1446829,"2 1 1 1 1 6 9 18 1 9 2 1 13 1 1 6 1 10 10 5 6 13 1 10 5 6 9 5 6 2 6 18 21 2 14 10 1 1 5 2 9 5 6 6 1 5 1 21 9 6 6 13"],
  [1446889,"1 6 9 18 1 9 2 1 13 1 1 6 1 10 10 5 6 13 1 10 5 6 9 5 6 2 6 18 21 2 14 10 1 1 5 2 9 5 6 6 1 5 1 21 9 6 6 13 2 17 5 2"],
  [1446901,"9 18 1 9 2 1 13 1 1 6 1 10 10 5 6 13 1 10 5 6 9 5 6 2 6 18 21 2 14 10 1 1 5 2 9 5 6 6 1 5 1 21 9 6 6 13 2 17 5 2 5 1"],
  [1552079,"6 14 10 25 14 6 33 5 2 6 9 1 26 13 6 2 6 1 2 10 6 1 6 5 5 1 10 1 10 1 5 9 1 30 1 6 6 2 1 5 6 1 1 5 5 6 1 1 13 5 13 21"],
  [1552121,"10 25 14 6 33 5 2 6 9 1 26 13 6 2 6 1 2 10 6 1 6 5 5 1 10 1 10 1 5 9 1 30 1 6 6 2 1 5 6 1 1 5 5 6 1 1 13 5 13 21 2 17"]
];
function apex(w){let a=w.slice(); for(let j=a.length-1;j>0;j--)for(let i=0;i<j;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];}
const expected=[[99,0],[72,1],[576,0],[192,1],[192,1],[1728,0],[1728,0]];
for(let k=0;k<panels.length;k++){
 const [label,raw]=panels[k], B=raw.split(' ').map(Number);
 const w=[], counts={}, byStart={};
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 function go(i,r){
  if(i===B.length){const a=apex(w);counts[a]=(counts[a]??0)+1;return;}
  for(const x of [B[i],B[i]+2]){const s=(r+2*x)%15;if(gcd(s,15)!==1)continue;w[i]=x;go(i+1,s);}
 }
 for(let s=1;s<15;s++)if(gcd(s,15)===1){
  const prior=Object.values(counts).reduce((v,n)=>v+n,0);go(0,s);
  const n=Object.values(counts).reduce((v,n)=>v+n,0)-prior;if(n)byStart[s]=n;
 }
 const [n,v]=expected[k];
 if(counts[v]!==n||Object.keys(counts).length!==1)throw Error('panel '+label);
 console.log(label,byStart,counts);
}

```

## Exact replay: the two-site sidecar

The sieve in this check creates the older model's fixture; the older model explicitly trusts the specified start residues.

```js
const specs=[[10,8933],[10,8951],[30,1446829],[30,1446889],[30,1446901],[30,1552079],[30,1552121]];
const N=1552121,com=new Uint8Array(N+1);
for(let i=2;i*i<=N;i++)if(!com[i])for(let j=i*i;j<=N;j+=i)com[j]=1;
const P=[];for(let i=3;i<=N;i+=2)if(!com[i])P.push(i);
const starts=new Set(specs.flatMap(([d,p])=>{
 const e=P.indexOf(p);return P.slice(e-d-22,e-d);
}));
const apex=w=>{let a=w.slice();for(let j=a.length-1;j>0;j--)for(let i=0;i<j;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];};

const windows=[], record=[];
for(const [d,p] of specs){
 const e=P.indexOf(p),S=P.slice(e-d-22,e+1);
 const b=S.slice(1).map((p,i)=>{const x=(p-S[i])/2,y=1+4*Math.floor((x-1)/4);return y+((x&1)!==(y&1));});
 const good=[],bad=[],tape=[], rec=[];
 function go(i,r,m){
  if(i===b.length){const yes=apex(tape)<=1;(yes?good:bad).push(m);rec.push({m,yes,tape:tape.slice()});return;}
  const p=S[i+1];for(const x of [b[i],b[i]+2]){
   const q=(r+2*x)%3;if(!q||(starts.has(p)&&q!==p%3))continue;
   tape[i]=x;go(i+1,q,q===p%3?m:m|(1n<<BigInt(P.indexOf(p)-P.indexOf(S[0]))));
  }
 }
 go(0,S[0]%3,0n);windows.push({p,S,good,bad});record.push({p,S,rec});
}
if(windows.map(w=>w.bad.length).join()!=="0,0,0,0,0,268,268")throw Error("bad totals");

const sites=[...new Set(record.slice(-2).flatMap(w=>w.S.slice(1)))].sort((a,b)=>a-b);
const bit=x=>1n<<BigInt(sites.indexOf(x));
let edges=[];
for(const w of record.slice(-2))for(const {yes,tape} of w.rec)if(!yes){
 let r=w.S[0]%5,m=0n;
 for(let i=0;i<tape.length;i++){r=(r+2*tape[i])%5;if(!r)m|=bit(w.S[i+1]);}
 if(!m)throw Error('unvetoed bad tape');
 if(edges.some(e=>(e&m)===e))continue;
 edges=edges.filter(e=>(e&m)!==m);edges.push(m);
}
const banks=[];
for(let i=0;i<sites.length;i++)for(let j=i;j<sites.length;j++){
 const b=bit(sites[i])|bit(sites[j]);
 if(edges.every(e=>e&b))banks.push([sites[i],sites[j]]);
}
if(edges.length!==8||String(banks)!=='1551793,1551887')throw Error('sidecar');
```
