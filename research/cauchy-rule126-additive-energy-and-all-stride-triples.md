# Rule 126 column energy and the all-stride triple census

The [no-four-term time-progression result](https://github.com/eliottcassidy2000/math/blob/6be0ebd76b4069f507af7f1281bbf02936a245d3/research/cauchy-rule126-four-term-progressions-forbidden.md) rules out one particular pattern, not additive structure generally. The same panel contains 0,1,4,5 in column 6, for instance: 0+5=1+4. This note counts all such relations with multiplicity. Its observation model is the [dual Gray incidence law](https://github.com/eliottcassidy2000/math/blob/22d846f1debae589c952d40c0b95fc9e687c7808/research/rule126-dual-gray-offset-intersections-all-spatial-moments.md). It complements the [Fibonacci bound in arbitrary arithmetic windows](https://github.com/eliottcassidy2000/math/blob/114113106ab2d664fae3619cf0a1d538301c65b3/research/rule126-no-four-term-live-progression-and-dyadic-triples.md).

For the dyadic panel of width 2^m let S_x be the live offsets in column x. Sum over all named columns. Let E_m count ordered a,b,c,d in S_x with a+b=c+d, and A_m count ordered a,b,c in S_x with a+b=2c.

```
E_0,E_1,E_2 = 1,7,41
E_(m+3) = 5 E_(m+2) + 6 E_(m+1) − 8 E_m

A_0,A_1 = 1,3
A_(m+2) = 3 A_(m+1) + 2 A_m
```

The exact **all positive strides** three-term count is (A_m−3^m)/2: subtract equal offsets and quotient by the two choices of endpoint order. If B_m=Σ_x |S_x|² (the previous spatial second moment), the number of unordered four-distinct equal-sum configurations is (E_m−2B_m−2A_m+3·3^m)/8. Explanation: equal pair multisets contribute 2B_m−3^m; precisely one doubled pair contributes 2(A_m−3^m); distinct pairs of four distinct elements each contribute eight orders. In particular the first genuine parallelograms occur at m=3, with four column-marked configurations.

## Descending transfer and small exact certificate

Maintain previous higher-bit mask p and signed arithmetic carry c. Start both at zero. Choose the next mask b. A nonempty mask fits iff it is supported in the one side of p (all claiming next bits must agree), and then its Gray bit is forced. An empty mask has weight two. If w(b) is the signed sum of its digits, update c to 2c−w(b), and require c to end at zero. The carry sign convention is c=minus the weighted prefix sum normalized to its least significant unit. For either coefficient list (1,1,−1,−1) or (1,1,−2), the remaining digits can cancel strictly less than two of these units, so only carries −1,0,1 are relevant.

For E, the 24 reachable (p,c) states lump, in order, into:
```
0: (0,0) (15,0)
1: (1,-1) (2,-1) (4,1) (8,1) (14,-1) (13,-1) (11,1) (7,1)
2: (5,0) (6,0) (9,0) (10,0)
3: (7,-1) (11,-1) (13,1) (14,1) (4,-1) (8,-1) (1,1) (2,1)
4: (12,0) (3,0)
```
The transition matrix is [[3,4,4,4,0],[0,1,0,2,1],[2,4,2,0,0],[0,0,0,2,0],[2,4,0,0,0]]. The terminal vector f=(1,0,1,0,1). Direct multiplication gives T³f=5T²f+6Tf−8f.

For A in reachable state order (0,0),(1,−1),(2,−1),(5,1),(6,1),(7,0),(4,0),(6,−1),(5,−1),(1,1),(2,1), the terminal vector f=(1,0,0,0,0,1,1,0,0,0,0), its first image is (3,1,1,0,0,3,2,1,1,0,0), and its second image is (11,3,3,0,0,11,8,3,3,0,0). Hence T²f=3Tf+2f. Both identities apply after every further multiplication, proving the recurrences.

This is the fixed public impulse of a comparison automaton, not a statistic of the Rule 30 center or the Gilbreath prime wall. The point is the distinction: a universal four-term *progression* exclusion is compatible with abundant equal-sum four-tuples. The carry bank counts what spacing and marginal survival information omit.

## Replay

Independent explicit sum histograms through width 512 agree with both transfers, the recurrences and the distinct-configuration count.

```js
function seq(m,C){
 let D=new Map([["0,0",1n]]),ans=[1n];
 for(let k=0;k<m;k++){
  const E=new Map();
  for(const [key,v] of D){
   const [p,c]=key.split(",").map(Number);
   for(let b=0;b<1<<C.length;b++){
    if((b&p)&&(b&~p))continue;
    const z=2*c-C.reduce((u,v,j)=>u+v*((b>>j)&1),0);
    if(Math.abs(z)>1)continue;
    const key2=b+","+z;E.set(key2,(E.get(key2)??0n)+(b?1n:2n)*v);
   }
  }
  D=E;ans.push([...D].filter(([k])=>k.endsWith(",0")).reduce((x,[_,v])=>x+v,0n));
 }
 return ans;
}
function verify(M=9){
 const u=seq(M,[1,1,-1,-1]),v=seq(M,[1,1,-2]);
 for(let m=0;m<=M;m++){
  const N=1<<m;let E=0n,A=0n,D=0n,B=0n; 
  for(let x=0;x<N;x++){
   const gray=x^(x>>1),S=[];
   for(let d=0;d<N;d++)if(!(d&~(gray^(d>>1))))S.push(d);
   const counts=new Int32Array(2*N-1),live=new Set(S);
   for(const a of S)for(const b of S)counts[a+b]++;
   E+=BigInt(counts.reduce((u,v)=>u+v*v,0));B+=BigInt(S.length**2);
   for(const a of S)for(const b of S)if((a+b)%2===0&&live.has((a+b)/2))A++;
   for(let s=0;s<counts.length;s++){
    const pairs=(counts[s]-(s%2===0&&live.has(s/2)?1:0))/2;
    D+=BigInt(pairs*(pairs-1)/2);
   }
  }
  if(E!==u[m]||A!==v[m]||8n*D!==E-2n*B-2n*A+3n*3n**BigInt(m))throw Error('histogram mismatch at '+m);
  if(m>=3&&E!==5n*u[m-1]+6n*u[m-2]-8n*u[m-3])throw Error('energy recurrence mismatch');
  if(m>=2&&A!==3n*v[m-1]+2n*v[m-2])throw Error('triple recurrence mismatch');
 }
 return M+1;
}
console.log(verify());
```
