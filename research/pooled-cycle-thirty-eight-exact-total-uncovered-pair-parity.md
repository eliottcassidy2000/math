# Exact total support 138 on the 38-cycle

In the [ten-cut 38-word closed signature model](https://github.com/eliottcassidy2000/math/blob/a01e5e93f90446761d8ccfb277ff5048d17bc407/research/pooled-cycle-thirty-eight-exact-nonlinear-peak-fourteen.md), the exact unrestricted total support is **138**. The witness has one support of size 12 and nine of size 14, so it simultaneously reaches the sharp peak. This extends [Euler's triple budget](https://github.com/eliottcassidy2000/abstract-structures/blob/6e3b04098dc0bd1373d85775288d9b6e831e0ad3/concepts/cut-codes/c38-triple-budget-and-exact-carrier-closure.md). The global optimum of peak support remains 14.

## Pair capacity and the few profiles left

Let \(a,b,c\) count the words of weights two, three, and four. Matched pairs are the supports of the weight-two words; they are disjoint. Weight-three supports constitute a triple packing on the ten named coordinates. Each vertex of a triple packing on ten points occurs in at most four triples, since there are just nine other vertices and each incident triple uses two different neighbors. Thus \(b\le13\), strengthening the raw pair count.

For a coordinate pair \(P\) not itself a matched pair let \(d_P\in\{0,1,2\}\) be the number of its endpoints covered by matched pairs, and \(t_P\in\{0,1\}\) say whether a weight-three word contains \(P\). A weight-four word through \(P\) cannot use any of those \(d_P\) mates or the third point of that weight-three word. The mates and the third point are distinct by the minimum distance. Each weight-four word must use a disjoint pair of remaining coordinates, so the number through \(P\) is at most
\[
\left\lfloor\frac{8-d_P-t_P}{2}\right\rfloor.
\]
In particular, compared with no triple, the charge of a triple is one at its same-status pairs and zero at its mixed pairs. A triple with zero or three matched vertices pays three; one with one or two pays one. Sum this ceiling over the named pairs, rather than charging all pairs the same.

The finite profile filter below imposes this inequality, the existing triple budget, pair capacities by type, and the elementary sphere inequalities by weight layer (radius-one spheres about signatures are disjoint). XOR closure requires the total to be even. At total at most 136, there are exactly five profiles left, all at 136:

| Word of weight zero or one | \(a\) | \(b\) | \(c\) | Weight-five words |
|---|---:|---:|---:|---:|
| neither | 3 | 13 | 19 | 3 |
| neither | 4 | 13 | 16 | 5 |
| neither | 5 | 13 | 13 | 7 |
| zero | 0 | 13 | 23 | 1 |
| singleton | 3 | 11 | 19 | 4 |

No heavier words occur in these surviving profiles.

## The uncovered-pair graph kills all five

The singleton profile uses eleven triples on the other nine coordinates. Their leave, the set of unused pairs in that nine-point complete graph, has just three edges. It would have to be the three disjoint matched pairs. But every leave degree is even, since the complete graph on nine points has even degrees and triangles remove even degrees. Impossible.

For every other candidate \(b=13\). Its leave on ten coordinates has six edges and every degree is odd. Therefore its degrees are one 3 and nine 1: exactly a three-leaf star plus three isolated pairs. In particular it has matching number four, ruling out \(a=5\).

Now fix a vertex \(v\). The weight-four supports through it correspond to edge-disjoint triangles in a **link graph** on the available other coordinates. Delete the mate of \(v\), if any; then delete the other matched edges and the edges of triple supports through \(v\). These forbidden edge sets are disjoint. If a link graph has \(E\) edges and \(o\) odd-degree vertices, its triangle packing number is at most \(\lfloor(E-o/2)/3\rfloor\): at least \(o/2\) edges must remain unused to carry the odd degrees.

* For \(a=0\), the center of the leave star has three packed triples through it and the other vertices four. The link bounds are 10 at the center and 9 elsewhere. Their sum 91 is less than the 92 vertex incidences required by 23 weight-four words.
* For \(a=3\), a covered noncenter has link bound 6, an uncovered noncenter at most 9, a covered center at most 7 and an uncovered center at most 10. These follow by deleting two or three matching edges and three or four triangle edges: a covered link starts on \(K_8\), an uncovered link on \(K_9\). In the covered case their vertex supports overlap by at least the sum of their sizes minus eight; in the uncovered case their symmetric difference has size at least the difference of their sizes. Whether or not the center is matched, the sum of link bounds is at most 73, less than the 76 required.
* For \(a=4\), normalize the leave to the star \(0\to\{1,2,3\}\) (unoriented) and pairs \(45,67,89\). The three triples through 0 use a perfect matching of the six nonleaves, avoiding the three leave pairs. There is exactly one edge between each pair of the three two-point groups, so independent swaps inside the groups normalize these triples to \(046,058,079\). The replay completes these triples in **18** ways by taking the first uncovered pair, and tests the **three** possible matchings of size four in each. The largest compatible stock of weight-four words in every resulting instance is **13**, by a small exact clique test on at most 44 legal four-sets. Sixteen are required. This last exclusion is a bounded enumeration, not an optimizer assumption.

Thus neither 134 nor 136 can occur. The 138-incidence witness below has 38 distinct signatures, pairwise distance at least three, and XOR zero; its ten distinct coordinate forms integrate to the pooled cuts. A finite feasibility search found the word list, but the upper bound uses only direct verification. This proof answers the uncovered-pair question directly: the parity leave forces a star joined to three isolated pairs, and the linked triangle leaves obstruct simultaneous use of the remaining triples.

Archive motives: the [Moore fixed-exterior pair trade](https://github.com/eliottcassidy2000/math/blob/3289ce7fb9158a13a46e339f68ee5732fe0362c2/research/moore57-fixed-exterior-trade-at-least-211.md) keeps named overlaps rather than their aggregate; the [Mersenne fourth-unit wheel](https://github.com/eliottcassidy2000/math/blob/3289ce7fb9158a13a46e339f68ee5732fe0362c2/research/gilbreath-mersenne-terminal-band-fourth-unit-wheel.md) improves a small alphabet only after imposing the actual carrier; and the [Erdős 242 eight-orientation test](https://github.com/eliottcassidy2000/math/blob/3289ce7fb9158a13a46e339f68ee5732fe0362c2/research/erdos242_prime_relay_eight_orientations_20261213.md) separates exclusions over all marked local cases from one tempting favorable realization.

## Replay of the two finite steps

The script first checks the surviving profiles and then the 54 normalized weight-four stock graphs. Its clique recursion uses only greedy coloring upper bounds and records exact maxima.

```js

const Bin=(n,k)=>{if(k<0||n<k)return 0;let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return Math.round(v);};
function candidates(M=138){
 const out=[];
 for(const e of [-1,0,1]){
 const a0=+(e===0),a1=+(e===1),N=38-a0-a1; 
 for(let a=0;a<=(e===0?0:e===1?4:5);a++)for(let b=0;b<=13;b++)for(let c=0;c<=30;c++){
  if(a+b+c>N||3*b+a>(e===1?36:45)||b+4*c+8*a>120)continue;
  const h=N-a-b-c,W=a1+2*a+3*b+4*c+5*h;
  if(W>M)continue;
  const A=Array(11).fill(0);[A[0],A[1],A[2],A[3],A[4]]=[a0,a1,a,b,c];
  function go(k,n,tot){
   if(k===11){
    if(n||tot%2||A.some((u,j)=>u+(j?11-j:0)*(A[j-1]??0)+(j+1)*(A[j+1]??0)>Bin(10,j)))return;
    out.push({W:tot,A:A.slice()});return;}
   for(let i=0;i<=n;i++){
    if(tot-k*n+(k+1)*(n-i)+k*i>M)continue; // tot includes all current n words at min weight k
    A[k]=i;go(k+1,n-i,tot+n-i);
   }
   A[k]=0;
  }
  go(5,h,W);
 }
 }
 return out;
}
function pairFilter(A){
 const [a0,a1,a,b,c]=A;
 const NM=10-2*a, N0=NM-a1;
 const P=[Bin(NM,2),NM*2*a,Bin(2*a,2)-a], Pa=[Bin(N0,2),N0*2*a,Bin(2*a,2)-a];
 for(let u=0;u<=b;u++)for(let v=0;v<=b-u;v++)for(let w=0;w<=b-u-v;w++){
  const z=b-u-v-w;
  if(u>Bin(N0,3)||v>2*a*Bin(N0,2)||w>Pa[2]*N0||z>Bin(2*a,3)-a*Math.max(0,2*a-2))continue;
  if(3*u+v>Pa[0]||2*v+2*w>Pa[1]||w+3*z>Pa[2])continue;
  if(6*c>4*P[0]+3*P[1]+3*P[2]-b-2*(u+z))continue;
  return true;
 }
 return false;
}

const F=candidates(136).filter(x=>pairFilter(x.A));if(F.length!==5||F.some(x=>x.W!==136)||F.map(x=>x.A.slice(0,6).join('')).sort().join(',')!==['00313193','00413165','00513137','10013231','01311194'].sort().join(','))throw Error('weight profiles');

const PA=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)PA.push([i,j]);
const pi=(i,j)=>PA.findIndex(([a,b])=>a===i&&b===j||a===j&&b===i);
const pm=([a,b,c])=>(1n<<BigInt(pi(a,b)))|(1n<<BigInt(pi(a,c)))|(1n<<BigInt(pi(b,c)));
let used=0n;for(const [a,b] of [[0,1],[0,2],[0,3],[4,5],[6,7],[8,9]])used|=1n<<BigInt(pi(a,b));
const tr0=[[0,4,6],[0,5,8],[0,7,9]];
tr0.forEach(t=>{used|=pm(t);});
const L=(1n<<45n)-1n,N=L^used;
const masks=[],members=[];for(let a=1;a<10;a++)for(let b=a+1;b<10;b++)for(let c=b+1;c<10;c++){const m=pm([a,b,c]);if((m&N)===m){masks.push(m);members.push((1<<a)|(1<<b)|(1<<c));}}
const through=PA.map((_,i)=>masks.map((m,j)=>(m>>BigInt(i)&1n)?j:-1).filter(j=>j>=0));
const out=[],root=tr0.map(t=>t.reduce((a,b)=>a|1<<b,0));
function walk(U,P){
 if(!U){out.push(P.slice());return;}
 let g=null;for(let i=0;i<45;i++)if(U>>BigInt(i)&1n){
  const T=through[i].filter(j=>(masks[j]&U)===masks[j]);if(!T.length)return;if(!g||T.length<g.length)g=T;if(T.length===1)break;}
 for(const j of g){P.push(members[j]);walk(U^masks[j],P);P.pop();}
}
walk(N,root.slice());

const K=(()=>{

const T0=[[0,1],[0,2],[0,3],[4,5],[6,7],[8,9]].map(V=>V.reduce((s,x)=>s|1<<x,0));
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
function matches(a){return Array.from({length:64},(_,s)=>s).filter(s=>pop(s)===a).map(s=>T0.filter((_,i)=>s>>i&1)).filter(A=>A.every((x,i)=>A.slice(i+1).every(y=>!(x&y))));}
function caps(T,A){
 const out=[];
 for(let v=0;v<10;v++){
  const P=A.find(x=>x>>v&1)??(1<<v);const N=Array.from({length:10},(_,i)=>i).filter(i=>!(P>>i&1));
  const f=A.filter(x=>!(x>>v&1)).concat(T.filter(x=>x>>v&1).map(x=>x^(1<<v)));
  const o=N.filter(u=>(N.length-1-f.filter(x=>x>>u&1).length)%2).length;
  out.push(Math.floor((N.length*(N.length-1)/2-f.length-o/2)/3));
 }
 return out;
}
function graph(T,A){
 const V=Array.from({length:1024},(_,w)=>w).filter(w=>pop(w)===4&&T.every(t=>(w&t)!==t)&&A.every(a=>(w&a)!==a));
 const G=V.map(x=>V.reduce((s,y,i)=>pop(x^y)>=3?s|1n<<BigInt(i):s,0n));
 return {V,G};
}
function maxClq(V,G,goal=99){
 let best=[];
 function split(X){
  const O=[],C=[];let k=0;
  while(X){k++;let Y=X;while(Y){
   const e=Y&-Y, i=e.toString(2).length-1;
   C.push(k);O.push(i);X^=e;Y&=~(G[i]|e);
  }}
  return [O,C];
 }
 function go(X,S){
  if(!X){if(S.length>best.length)best=S.slice();return;}
  const [O,C]=split(X);
  for(let j=O.length-1;j>=0;j--){if(S.length+C[j]<=best.length||best.length>=goal)return;
   const i=O[j],e=1n<<BigInt(i);S.push(i);go(X&G[i],S);S.pop();X^=e;
  }
 }
 go((1n<<BigInt(V.length))-1n,[]);return {size:best.length,w:best.map(i=>V[i]),stock:V.length};
}
return out.flatMap(t=>matches(4).map(A=>{const {V,G}=graph(t,A),r=maxClq(V,G);return {...r,t,A};}));

})();if(out.length!==18||K.length!==54||K.some(x=>x.size!==13||x.stock>44))throw Error('quad stock');

const B=[81,289,641,532,274,152,388,162,328,14,578,100,552,0,27,54,92,105,172,177,197,202,214,263,312,354,393,464,525,547,624,658,716,778,785,806,836,928];
const pc=x=>{let i=0;for(;x;x&=x-1)i++;return i;};
const cols=Array.from({length:10},(_,i)=>B.map(x=>x>>i&1).join(""));if(B.length!==38||new Set(B).size!==38||B.reduce((s,x)=>s^x,0)||B.some((x,i)=>B.slice(i+1).some(y=>pc(x^y)<3))||new Set(cols).size!==10||cols.map(c=>c.split('1').length-1).join()!=="12,14,14,14,14,14,14,14,14,14")throw Error("witness");
```
