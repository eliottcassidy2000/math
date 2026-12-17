# Two adjacent Gilbreath children can meet hot and forget the first cooling address

Use half-gaps of consecutive odd primes. The local question is whether a dyadic seam that retains the right child's entire triangle, the left/right address, parity, and the exact glued apex can also certify whether and when the left boundary first dropped to height at most one. **It cannot**, even if the apex is the first odd left-boundary value, equals 3, and is the *first* meeting of the two compared left boundaries.

At depth four, consider the following two pairs. Each starts at the indicated consecutive prime, with the given complete half-gap word.

| Start | Half-gaps | Left rail at depths 0–4 |
|---:|---|---|
| 124,489 | (2,10,8,6,1) | (2,8,6,6,3) |
| 3,411,787 | (8,10,8,6,1) | (8,2,0,0,3) |
| 1,395,553 | (2,10,8,10,5) | (2,8,6,6,3) |
| 6,520,867 | (8,10,8,10,5) | (8,2,0,0,3) |

Within each pair, all five input parities agree; the right child's four half-gaps, and therefore all its values, are identical. Its terminal height is 3. The two left child heights at the last gate are 6 and 0, and both give |left−3|=3. One path has never been cold; the other first cools at depth two, stays cold at depth three, and reenters the hot set at the meeting. The final exact odd height and the entire shared child are therefore insufficient as a certificate for the earlier crossing. An authenticated bit saying *whether the left path has already cooled before the seam* separates the two histories, and an authenticated first address is required if the purpose is to recover the time itself. Carrying that address forward is elementary: if it is already present, leave it unchanged; otherwise a new cold value records its own address.

The geometric minimality check here concerns the stated **depth-four hot-seam model**, not other endpoint requirements. Below height cap 8 there is no positive-integer example with even first four inputs, an odd fifth, a common suffix, distinct histories, and terminal 3 as their first meeting. At cap 8 or 9 the eight matching pairs all fail individual prime admissibility. At cap 10, 46 integer pairs meet the tests, seven are individually admissible, and precisely the two displayed pairs have admissible **unions**. Thus cap 10 is sharp among actual consecutive odd-prime examples in this model. A union has at most 11 offsets, so the common wheel test only needs primes through 11; that admissibility does not assert the observed start primes agree on all those residues.

This complements the [cold rejoin examples](https://github.com/eliottcassidy2000/math/blob/855eaae526e18999f91108fa1dc63f0fc629ce77/research/gilbreath-first-crossing-gluing-cap-three-counterexamples.md) and the [dyadic height checksum](https://github.com/eliottcassidy2000/math/blob/ee7346efeed5213b3f9265648778ef4322234a19/research/gilbreath-dyadic-height-one-bit-prime-wheel-alias.md). Here even an exact certificate of the glued value cannot tell which crossing history produced it. The prime-2 boundary is not part of the example.

## Exact replay

```js

const P=[3,5,7,11];
const offsets=g=>{let x=0;return [0,...g.map(a=>x+=2*a)];};
const admissible=A=>P.every(p=>new Set(A.map(x=>x%p)).size<p);
function left(g){const x=[];while(g.length){x.push(g[0]);g=g.slice(1).map((z,i)=>Math.abs(z-g[i]));}return x;}
const first=x=>x.findIndex(v=>v<=1);
function census(cap){
 let all=0,individual=0,union=0,W=[];
 for(let a=2;a<=cap;a+=2)for(let b=a+2;b<=cap;b+=2)
 for(let c=2;c<=cap;c+=2)for(let d=2;d<=cap;d+=2)for(let e=2;e<=cap;e+=2)for(let f=1;f<=cap;f+=2){
  const A=[a,c,d,e,f],B=[b,c,d,e,f],x=left(A),y=left(B);
  if(x[4]!==3||y[4]!==3||first(x)===first(y)||x.slice(0,4).some((v,i)=>v===y[i]))continue;
  all++;const X=offsets(A),Y=offsets(B);
  if(admissible(X)&&admissible(Y))individual++;
  if(admissible(X.concat(Y))){union++;W.push([A,B]);}
 }
 return {all,individual,union,W};
}
const C=[...Array(9)].map((_,j)=>census(j+2));
if(C.slice(0,6).some(a=>a.all)||C[6].all!==8||C[7].all!==8||C[7].individual||C[8].all!==46||C[8].individual!==7||C[8].union!==2)
 throw Error("cap bounds");
const starts=[124489,3411787,1395553,6520867];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(const [i,g] of C[8].W.flat().entries()){
 const p=starts[i],A=offsets(g);
 for(let j=0;j<=A.at(-1);j++)if(prime(p+j)!==A.includes(j))throw Error("consecutive primes");
}

```
