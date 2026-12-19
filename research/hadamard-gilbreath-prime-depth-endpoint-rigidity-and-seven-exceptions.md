# Gilbreath endpoint rigidity at prime depth, and its first mixed chambers

This extends [the strict depth-three endpoint criterion](https://github.com/eliottcassidy2000/math/blob/ec38e5e25e63ad35e0f488fafe71b1512535884e/research/weil-gilbreath-depth-three-endpoint-sign-classification.md). Fix a strict chamber of the absolute-difference array on p+1 positive gaps, where p is an odd prime. Call it endpoint-only if the depth-p linear read modulo p has zero coefficients at every interior input. This is a statement about linear identities on chambers, not about a chance congruence on an individual prime window.

## Two universal necessary conditions
1. The entire first comparison row has uniform sign.
2. The first two and last two signs in each remaining row of length at least two agree (separately).

For the first, let w_0,...,w_(p−1) be the downstream coefficient row, for reading the apex from the output of the first comparison row; let s_j be that row's signs. Vanishing of input interior coefficients gives s_(j−1) w_(j−1)=s_j w_j mod p for every j. The common residue is ±1 because the two extremal routes have a single path with unit coefficient. Hence the w_j are all ±1 mod p. Their sum is zero, since the downstream map starts with a difference and kills constants. A sum of p signs for odd prime p can be divisible by p only when all p signs agree (zero is excluded by parity). Thus all s_j agree.

For the second, the coefficient adjacent to the left endpoint consists of p signed paths with the same unsigned-difference parity. The paths are indexed by the step at which they first enter the leftmost column; each path contains just one step left. Their sum vanishes mod p only if their sign products agree. The ratio of the products of adjacent paths is the ratio of the first two comparison signs in the layer where they branch differently. Thus the two signs agree in every corresponding layer. Reflect the argument for the right boundary. Flipping the signs of a whole layer multiplies every coefficient by −1 and does not affect endpoint-only status. Every sign array has a strict positive integer realization: work backward from a positive apex by integrating the signed entries of the known row, and add a constant to make the row positive.

## Exact classification at p=3,5,7
Normalize the first sign of each layer to +. The universal conditions leave respectively 1, 2, and 64 candidates, and the apex coefficient recurrence finds respectively 1, 1, and 5 endpoint-only chambers. At p=7 the five words, listed from input to apex, are
```
+++++++/++++++/+++++/++++/+++/++/+
+++++++/++-+--/+++++/++--/+++/++/+
+++++++/++-+--/++-++/++--/+++/++/+
+++++++/++--++/+++--/++--/+++/++/+
+++++++/++--++/++---/++--/+++/++/+
```
For example the last chamber is realized by the half-gap row (1,21,44,80,92,93,96,100). Thus layer-by-layer uniformity stops being necessary at depth seven, although the initial row and both two-sign boundaries remain forced at every odd prime depth. The strict positive integer construction is not a consecutive-prime realization. In a sieve of 348,504 nine-prime windows up to 5,000,000 there was no strict window satisfying even both necessary conditions, so this finite sample gives no actual-prime mixed witness.

## Replay
The recurrence sends a downstream coefficient row w to the next row by adding (−s_j w_j,+s_j w_j) at positions (j,j+1). Test all interior residues. The same code filtered by the boundary constraints, with the prime changed to 3 or 5, gives the smaller cases.
```js
function calc7(){
 let left=0,out=[];
 function rec(L,row,s){
  if(!L){left++;if(row.slice(1,-1).every(x=>x%7===0))out.push(s.slice().reverse());return;}
  const n=row.length;
  for(let m=0;m<(1<<(n-1));m++){
   const S=[1,...Array.from({length:n-1},(_,j)=>(m>>j&1)?-1:1)];
   if(n===7&&m)continue;
   if(n>1&&(S[0]!==S[1]||S[n-2]!==S[n-1]))continue;
   const b=Array(n+1).fill(0);
   for(let j=0;j<n;j++){b[j]-=row[j]*S[j];b[j+1]+=row[j]*S[j];}
   rec(L-1,b,[...s,S]);
  }
 }
 rec(7,[1],[]);
 function lift(rows){
  let r=[1];for(let j=rows.length-1;j>=0;j--){const v=[0];r.forEach((y,k)=>v.push(v.at(-1)+rows[j][k]*y));const m=Math.min(...v);r=v.map(x=>x-m+1)}return r;
 }
 return {left,out:out.map(S=>({signs:S.map(y=>y.map(z=>z>0?"+":"-").join("")).join("/"),seed:lift(S)}))};
}
function primeAudit(limit){
 const P=[],p=new Uint8Array(limit+1);for(let k=2;k<=limit;k++)if(!p[k]){if(k>2)P.push(k);for(let j=k*k;j<=limit;j+=k)p[j]=1;}
 const wants=new Map(calc7().out.map((x,i)=>[x.signs,i])),N=Array(5).fill(0),first=Array(5).fill(null);let all=0;
 for(let j=0;j+8<P.length;j++){
  let x=Array.from({length:8},(_,k)=>(P[j+k+1]-P[j+k])/2),r=[],ok=true;
  while(x.length>1){
   const d=x.slice(1).map((v,k)=>v-x[k]);
   if(!d[0]||d[1]===0||(d[0]*d[1]<0)||d.some(v=>v===0)||d.at(-1)*d.at(-2)<0||(x.length===8&&d.some(v=>d[0]*v<0))){ok=false;break;}
   r.push(d.map(v=>v*d[0]>0?"+":"-").join(""));x=d.map(Math.abs);
  }
  if(!ok)continue;all++;const key=r.join("/"),i=wants.get(key);
  if(i!==undefined){N[i]++;if(!first[i])first[i]=[P.slice(j,j+9),x[0]];}
 }
 return {N,first,all,windows:P.length-8};
}
console.log(calc7(),primeAudit(5000000));
```
