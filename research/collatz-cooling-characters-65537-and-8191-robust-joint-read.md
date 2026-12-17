# Shifted quadratic characters read Pell cooling at 65,537 and 8,191

Let χ be the quadratic character at the indicated odd prime, and let n be the original integer seed. The following character reads never give zero on their domains and need neither signs of Pell coordinates nor the terminal heights.

- On **every marked ray of the twenty-odd 29-step word**, χ(n+7) modulo 65,537 is +1 for two cooling halvings and −1 for three. Seven is the smallest absolute shift that works among shifted characters. Exactly 8,193 shifts give a nonzero separating bit, allowing either output polarity. The unshifted character does not work.
- On the **four fourteen-odd 22-step rays**, χ(n+84) modulo 8,191 reads the cooling bit. Add χ(n+139) to recover the **family and cooling jointly**. No two shifted-character reads can do so with both shift magnitudes below 139: every joint two-bit code must be constant within each family/cooling label, with two different balanced cuts. The smallest absolute family-only shift is −224.

The odd prime cutoffs and all lower-modulus blindness come from the [twenty-odd order proof](https://github.com/eliottcassidy2000/math/blob/917fcd023cdfd66a9aa51b2730cc6a5878432e35/research/collatz-twenty-odd-cooling-branches-first-odd-modulus-65537.md) and [fourteen-odd order proof](https://github.com/eliottcassidy2000/math/blob/05f157b4b874a0144884ef3621fdf23ce01f4a0a/research/collatz-fourteen-odd-cooling-first-odd-modulus-8191.md). This is not a read of a fresh-edge mark or a claim about other repair words.

## Residues and exact counts

The [twenty-odd marked reflection](https://github.com/eliottcassidy2000/math/blob/b1a5b462b3e101831f4e6f45ea4c896444c6f104/research/collatz-twenty-odd-full-marked-pell-reflection-and-near-wall-fresh-sieve.md) gives two live norm representatives and their conjugates with the four initial exponents used in the replay. Starting from their known norm, their residues can be reconstructed with two continued-fraction receipts rather than printing the integer points. For f=5 let M=N/f²; take convergent a/b to (z+√D)/M. Then (X,Y)=f(Ma−zb,b). The replay verifies the norm and the residues used to identify the two marked starters. Multiplying by the marked unit of order eight at 65,537 leaves the same two residue sets on all four rays: {7615,37517} and {18205,26927}, for two and three halvings respectively. The least positive good shift is 7 and the largest residue representative is 65,523, so the smallest absolute negative good shift is 14.

The four seed sets at 8,191 are {4415,5022}, {220,1026}, {3518,5919}, {217,1029}, in order A/two, A/three, B/two, B/three. The three balanced cut types are cooling, cooling XOR family, and family, with respectively 60, 58 and 66 distinct nonzero shifted-character calibrations (each cut counted up to relabeling its outputs). This is a Paley-style translation count on a marked residue board: the prime determines the possible shifts; the retained label determines which cuts are useful. The exhaustive checks just build the quadratic residue mask and scan every translate.

## Sharp fault budgets

In the twenty-odd case only two labels are being read. Any of the 8,193 separating calibrations gives the same underlying bit up to polarity; d distinct calibrations give distance d, with exactly d reports needed. In the fourteen-odd case there are four labels. Choosing one seed representative from each, each binary report contributes at most four to the sum of the six pairwise distances, and distance d requires at least 6d total. Thus m≥ceil(3d/2). To attain it, combine distinct physical shifts in the three balanced cut types. Every pair of labels is separated by exactly two of the three types. For d=2r use r of each; for d=2r+1 use r,r+1,r+1. This works through d=117 by the stated capacities. In particular there are sharp budgets of three for one erasure, five for one wrong report, six for one wrong plus one erased, and eight for two wrong reports. Unlike using just the abstract cut type, different physical shifts provide distinct reads even when they encode the same cut. The fault is in a reported bit, not in the shared underlying seed.

```js
const D=20945872230n,N=4837154307850n,p=65537n,Q=294912n;
const mod=(a,m=p)=>(a%m+m)%m;
function mul([a,b],[c,d],m){return [mod(a*c+D*b*d,m),mod(a*d+b*c,m)];}
function pow(x,k,m){let z=[1n,0n];for(;k;k>>=1n,x=mul(x,x,m))if(k&1n)z=mul(z,x,m);return z;}
const inv=(x,m)=>pow([x,0n],m-2n,m)[0];
function floor(a,b){if(b<0n)return floor(-a,-b);return (a-mod(a,b))/b;}
function rep(z,T){
 const m=N/25n;let P=z,Q=m,U=0n,u=1n,V=1n,v=0n;
 for(let i=0;i<=T;i++){
   const a=floor(P+144726n+(Q<0n?1n:0n),Q);
   [U,u]=[u,a*u+U];[V,v]=[v,a*v+V];
   P=a*Q-P;Q=(D-P*P)/Q;
 }
 const x=5n*(m*u-z*v),y=5n*v;
 if(x*x-D*y*y!==N)throw Error("norm");
 return [x,y];
}
const R=rep(126217991262n,1395),T=rep(67268181052n,9931);
if(R.map(x=>x%Q).join()!=="211240,245109"||T.map(x=>x%Q).join()!=="172124,98073")throw Error("mark");
for(const [K,k,c] of [[R,494n,1],[T,24081n,0],[[R[0],-R[1]],24082n,0],[[T[0],-T[1]],495n,1]]){
 let w=mul(K,pow([4343n,38227n],k,p),p);
 const B=[new Set(),new Set()],z=inv(32768n,p),d=inv(D/6n,p);
 for(let j=0;j<8;j++){
   const q=mod(w[0]*z);
   B[(j+c)%2].add(Number(mod((1n<<20n)*(4n*q*q+5n)*d-1n)));
   w=mul(w,[2040n,62268n],p);
 }
 if(B.map(s=>[...s].sort((a,b)=>a-b).join()).join("/")!=="7615,37517/18205,26927")throw Error("cooling residues");
}
function cuts(p,sets){
 const sq=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p));
 const chi=x=>{const r=(x%p+p)%p;return !r?0:sq.has(r)?1:-1;};
 const Q={};
 for(let b=0;b<p;b++){
   const rows=sets.map(A=>A.map(x=>chi(x+b)));
   if(rows.some(A=>!A[0]||A.some(y=>y!==A[0])))continue;
   const key=rows.map(a=>Number(a[0]===rows[0][0])).join("");
   (Q[key]??=[]).push(b);
 }
 return Q;
}
const B=cuts(65537,[[7615,37517],[18205,26927]])["10"];
if(B.length!==8193||B[0]!==7||B.at(-1)!==65523)throw Error("twenty-odd shifts");
const A=cuts(8191,[[4415,5022],[220,1026],[3518,5919],[217,1029]]);
for(const [k,n,c] of [["1010",60,84],["1001",58,139],["1100",66,-224]]){
 let a=A[k].map(x=>x>4095?x-8191:x).sort((a,b)=>Math.abs(a)-Math.abs(b));
 if(a.length!==n||a[0]!==c)throw Error("fourteen-odd shifts");
}
console.log("twenty-odd",B.slice(0,8),"fourteen-odd",Object.fromEntries(Object.entries(A).map(([k,a])=>[k,a.length])));
```

## Cross-prime calibration and an arithmetic checksum

Using the same shift at both 65,537 and 8,191, the minimum absolute shift is −467, when each read may have its own polarity. At −467, square means three halvings at 65,537, but two at 8,191. If the polarity must agree, the first shift is +2527 and square means two halvings at both. The count 8,193 at 65,537 is for strict nonzero characters; counting zero as nonsquare adds exactly the shifts 38,610 and 47,332.

A check on the seed reconstruction at 65,537 is that the inverse of 3,490,978,705 is **19,577**: reduce the base before exponentiating if using binary64 arithmetic. Beginning the repeated squaring with the unreduced integer loses exactness. The stated tables use BigInt throughout the Pell and inverse computation.

```js
const P=[65537,8191];
const G=[[[7615,37517],[18205,26927]],[[4415,5022,3518,5919],[220,1026,217,1029]]];
const T=P.map(p=>new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p)));
const chi=(i,x)=>{let p=P[i],r=(x%p+p)%p;return r===0?0:T[i].has(r)?1:-1;};
if(3490978705n*19577n%65537n!==1n)throw Error("inverse");
function flag(i,s,weak=false){
 const [a,b]=G[i].map(R=>R.map(x=>weak?(chi(i,x+s)===1?1:-1):chi(i,x+s)));
 return a[0]&&a.every(x=>x===a[0])&&b.every(x=>x===-a[0])?a[0]:0;
}
const found={};
for(let j=0;j<=4473;j++)for(let s of j?[j,-j]:[0]){
 const [a,b]=P.map((_,i)=>flag(i,s));
 if(a&&b)found[[a,b]]??=s;
}
if(found["-1,1"]!==-467||found["1,-1"]!==2200||found["1,1"]!==2527||found["-1,-1"]!==4473)
 throw Error("common shifts");
const extra=[];
for(let s=0;s<P[0];s++)if(flag(0,s,true)&&!flag(0,s))extra.push(s);
if(extra.join()!=="38610,47332")throw Error("zero convention");
```
