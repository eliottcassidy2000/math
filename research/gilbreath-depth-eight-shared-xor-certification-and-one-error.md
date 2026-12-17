# Five pooled bits for the pinned depth-eight audit, nine with one bad report

Use the [exact-endpoint audit](https://github.com/eliottcassidy2000/math/blob/fd2d45f6b9b759686e4c3c499c0b6dc42587ab3a/research/ramanujan-gilbreath-depth-eight-sharp-bit-audit-and-mod-eight-lift.md): pin 2, assume the first seven wall heights are 1, and distinguish terminal height 1 from other heights on a prime-valued tape, not necessarily consecutive. The terminal prime is supplied reliably to the **decoder**. We require a single fixed bank of XORs of input bits, **independent of the terminal prime**. In contrast, the earlier individual-bit model allows endpoint-specific banks and does not charge XORs as one physical read.

| Bits accessible to the XORs | Clean reports | One flagged erasure | One arbitrary wrong report |
|---|---:|---:|---:|
| Mod 32 | **6** | **7** | 9 or 10 |
| Mod 64 | **5** | **6** | **9** |

These are pooled reports; protection against a corrupt pooled report is not protection against a raw bit that flips in several pools. With raw individual reports, even giving every bit is insufficient for one erasure or one wrong report: terminal prime 29, common prefix (2,3,5,7,11,13,17), and one remaining interior prime 23 vs 19 give heights 1 vs 3 and differ at exactly one input bit.

## Universal endpoint-oblivious parity banks

There are 28 candidate eight-prime prefixes by exact inverse folding. Terminal primes for which some prefix answers yes form a list of 24. For other terminal primes output no without any report. Form a graph on prefixes by joining two if there exists one of those 24 terminal primes for which both prefixes are permissible but give different answers. Equivalently, for every such edge, store the XOR of the two input bit words in a conflict set D.

Pack the nonconstant interior sites 5,6,7 (zero-based), in groups of four bits for mod 32, or five bits for mod 64, discarding each known oddness bit. A report mask w reads parity(w AND word). For mod 32 the six masks below separate all 218 distinct conflict differences:

    1, 2, 288, 576, 1040, 2096.

For mod 64 the five masks below separate all 234 distinct conflict differences, and in fact identify all 28 prefixes:

    128, 1121, 2112, 8291, 20545.

One further report equal to the XOR of the clean bank supplies one-erasure protection. Conversely, if an erasure-safe bank deletes any one chosen report, the remainder must be a clean bank in the same model, proving sharpness for erasures.

The mod-32 lower bound is stronger than a counting bound because of linearity. The conflict differences span dimension nine; five linear reports would leave a kernel of dimension at least four inside that span. Every kernel vector must avoid D. Enumerate candidate kernel bases in reduced echelon form, adding each vector after checking its entire translate of the smaller subspace. The exact search, in 1,044 nodes, finds no four-dimensional subspace. The replay records the basis order, with no solver or heuristic assumptions.

## Why nine reports, and not eight, correct a lie

The conflict graph contains an explicit **25-clique** checked in the replay. The decoder need not face all pairs at one terminal prime: a fixed bank must nonetheless separate each pair, since each has *some* shared terminal prime witnessing different answers. Consequently even arbitrary binary report functions need five clean bits, and a one-error bank must give the clique a binary code of minimum distance at least three. The classical value A(8,3)=A(9,4)=20 follows from [Best–Brouwer–MacWilliams–Odlyzko–Sloane](https://neilsloane.com/doc/Me54.pdf), with the equality of the two parameters by parity extension and puncturing. Hence eight binary reports cannot correct one lie in this endpoint-oblivious model.

Append four check XORs to the mod-64 bank. Assign its five information positions the four-bit nonzero syndrome columns 3,5,6,9,10, and use the four unit columns for the checks. The resulting nine masks are distinct:

    128, 1121, 2112, 8291, 20545, 9346, 22657, 3105, 28706.

All columns are distinct and nonzero, so the nine-bit report code has minimum distance at least three. For mod 32, the six information positions can similarly be protected by four checks, giving the upper bound ten. The mod-32 one-error optimum is not decided here. None of this establishes a prime-2 wall proof: the promised prefix family includes tapes that skip primes.

## Exact replay

```js

function prime(n){for(let k=2;k*k<=n;k++)if(n%k===0)return false;return n>=2;}
function edge(c,x){let a=[x];for(const y of c)a.push(Math.abs(a.at(-1)-y));return a;}
function next(c){let S=new Set([1]);for(const c0 of [...c].reverse()){let N=new Set;for(const s of S){N.add(c0+s);if(c0>=s)N.add(c0-s);}S=N;}return [...S].filter(x=>x>c[0]&&prime(x));}
let A=[{a:[2],c:[2]}];for(let j=0;j<7;j++)A=A.flatMap(({a,c})=>next(c).map(x=>({a:[...a,x],c:edge(c,x)})));
const bp=(a,bits)=>[5,6,7].reduce((m,j,i)=>m|((a[j]>>1&((1<<bits)-1))<<(bits*i)),0);
const ends=[...new Set(A.flatMap(o=>next(o.c)))].sort((a,b)=>a-b);
function D(bits,eps=ends){
 const V=new Set;let pairs=0;
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)
 if(eps.some(p=>p>A[i].c[0]&&p>A[j].c[0]&&((edge(A[i].c,p).at(-1)===1)!==(edge(A[j].c,p).at(-1)===1)))){
  V.add(bp(A[i].a,bits)^bp(A[j].a,bits));pairs++;
 }return [V,pairs];
}

function parity(x){x^=x>>8;x^=x>>4;return 0x6996>>(x&15)&1;}
function basis(A){let b=[];for(let v of A){for(const x of b)v=Math.min(v,v^x);if(v)b.push(v),b.sort((a,b)=>b-a);}return b;}
function solve(bits){
 const [U]=D(bits),B=basis([...U]),n=B.length;
 let enc=[0];for(const v of B)enc=enc.concat(enc.map(x=>x^v));
 const mask=enc.map(x=>U.has(x));
 function find(k){
  let calls=0;
  function rec(p,P,S,vec){
   calls++;
   if(vec.length===k)return vec;
   for(let j=p;j<n-(k-vec.length)+1;j++){
    const free=((1<<j)-1)^P;
    for(let w=free;;w=(w-1)&free){
      const u=w|1<<j;
      if(!mask[u]&&S.every(x=>!mask[x^u])){
        const r=rec(j+1,P|1<<j,S.concat(S.map(x=>x^u)),vec.concat(u));if(r)return r;
      }
      if(!w)break;
    }
   }
   return null;
  }
  return [rec(0,0,[0],[]),calls];
 }
 let rows=[];
 for(let k=n-5;k>=0;k--){const [K,c]=find(k);rows.push([k,c,K]);if(K){
  const small=new Set();for(let x=1;x<1<<n;x++)if(K.every(y=>!parity(x&y)))small.add(x);
  const obs=[];let span=[0];
  for(let x=1;x<1<<3*bits&&obs.length<n-k;x++){
    const y=B.reduce((a,v,i)=>a|parity(v&x)<<i,0);
    if(small.has(y)&&!span.includes(y)){obs.push(x);span=span.concat(span.map(z=>z^y));}
  }
  return {n,rows,obs};
 }}
}

const outcomes=[solve(4),solve(5)];
if(JSON.stringify(outcomes.map(z=>[z.n,z.rows,z.obs]))!==
  '[[9,[[4,1044,null],[3,4,[22,41,203]]],[1,2,288,576,1040,2096]],[10,[[5,4059,[29,78,141,258,518]]],[128,1121,2112,8291,20545]]]')
  throw Error("kernel census");
const [U]=D(4),V=A.map(o=>bp(o.a,4));
const Q=[3560,4072,1512,2024,2792,1256,744,3992,2968,3736,4024,2950,2438,2966,3734,2809,761,1273,1529,2041,697,3769,4025,1257,1513];
if(Q.some((x,i)=>!V.includes(x)||Q.slice(i+1).some(y=>!U.has(x^y))))throw Error("clique");
const B=outcomes[1].obs,C=[3,5,6,9,10],R=B.concat([0,1,2,3].map(i=>B.reduce((a,x,j)=>a^((C[j]>>i&1)?x:0),0)));
if(new Set(R).size!==9||new Set(A.map(o=>B.map(x=>parity(x&bp(o.a,5))).join())).size!==28||
 [...D(5)[0]].some(x=>R.filter(y=>parity(x&y)).length<3))throw Error("error bank");

```
