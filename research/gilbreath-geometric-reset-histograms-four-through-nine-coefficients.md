# Exact minimum masses for geometric reset collisions through nine coefficients

Continuing the [two- and three-coefficient finite-carry theorem](https://github.com/eliottcassidy2000/math/blob/f6683ac06a0d0a739be2c49feaf5f5102e6217ac/research/cauchy-gilbreath-geometric-reset-collision-with-many-widths.md), the minimum equal masses for matching q=2 through 9 reset coefficients on one rational geometric progression are
```
7, 18, 40, 96, 188, 430, 861, 2216.
```
Support on either side and exponent gaps are unrestricted. Every minimum has exactly one reduced pattern up to dilation and exchanging the two sides; all are dyadic. These are abstract histograms, not legal tape witnesses.

## Shortest paths on quotient carries

Pass to reciprocal widths proportional to powers of r=A/B>1. Write P as the signed coefficient polynomial, remove initial common exponent and choose positive constant coefficient. The conditions are P(1)=0 and a root at r of order at least q. Primitive polynomial divisibility makes A^q divide the constant coefficient. Every reported dyadic upper bound is below 3^q, so no r other than 2 can attain or improve it.

Set Q=P/(X−2)^q, an integer polynomial. The series
```
(X−2)^(−q) = (−2)^(−q) sum_{j≥0} binom(q+j−1,j) X^j/2^j
```
bounds every quotient coefficient in absolute value by M/2^q times max_j binom(q+j−1,j)/2^j when each side of P has mass ≤M. Use M, not 2M: all convolution coefficients have one sign, and each side separately has no more than M. The maximum is at j=q−2 and q−1. Keep the last q quotient coefficients and the current signed imbalance of P. Given the state, reading one more quotient coefficient z produces the next coefficient a of P by convolution. Its permitted values are a single residue class mod 2^q. A state with a smaller accumulated absolute cost and the same imbalance has used no more positive or negative budget, so dominates every costlier path to that state. Integer Dijkstra weights |a| now give the true minimum; a finite path finishes when the quotient memory and signed imbalance are both zero. Shortest predecessors recover all minima; an all-zero self-loop at a completed state is ignored. There are no other zero-cost cycles, since a nonzero periodic quotient tail would have to satisfy the homogeneous recurrence whose characteristic root is 1/2.

Every minimum found here also has P(−1)=0: otherwise 2·3^q divides P(−1), while |P(−1)|≤2M<2·3^q at the minimum. Equivalently, even exponents and odd exponents each balance their signed masses separately. For q≥4 in this table, P also vanishes at a primitive cube root: otherwise its nonzero norm has absolute value at least 3·7^q from the factors X−1 and (X−2)^q, exceeding (2M)². Thus all three residue classes mod 3 balance separately too. These are necessary at the observed minima, not an asymptotic assertion for arbitrary q.

## Witnesses and checked budgets

Coefficients are in ascending exponent order for reciprocal widths; reverse to list increasing physical widths. The positive and negative sums each equal the stated minimum.
```
[
 [
  2,
  9,
  2,
  7,
  [
   4,
   0,
   -3,
   -3,
   0,
   3,
   -1
  ]
 ],
 [
  3,
  18,
  3,
  18,
  [
   8,
   -4,
   -6,
   -3,
   3,
   6,
   -5,
   1
  ]
 ],
 [
  4,
  40,
  6,
  40,
  [
   16,
   0,
   -8,
   -8,
   1,
   -6,
   -6,
   9,
   8,
   -1,
   -10,
   6,
   -1
  ]
 ],
 [
  5,
  160,
  21,
  96,
  [
   32,
   -16,
   -16,
   -8,
   10,
   -13,
   -6,
   24,
   7,
   -10,
   -19,
   22,
   -8,
   1
  ]
 ],
 [
  6,
  432,
  53,
  188,
  [
   64,
   0,
   -16,
   -16,
   -52,
   -24,
   -7,
   47,
   9,
   18,
   -11,
   -2,
   -30,
   7,
   34,
   -29,
   9,
   -1
  ]
 ],
 [
  7,
  500,
  56,
  430,
  [
   128,
   -64,
   -32,
   -16,
   -88,
   4,
   10,
   101,
   -29,
   27,
   -40,
   7,
   -58,
   44,
   61,
   -92,
   47,
   -11,
   1
  ]
 ],
 [
  8,
  1100,
  115,
  861,
  [
   256,
   0,
   0,
   0,
   -160,
   -64,
   -48,
   -112,
   -15,
   68,
   -39,
   175,
   -44,
   86,
   -28,
   -114,
   -11,
   27,
   -14,
   108,
   -38,
   -116,
   129,
   -57,
   12,
   -1
  ]
 ],
 [
  9,
  2300,
  225,
  2216,
  [
   512,
   256,
   -256,
   0,
   -320,
   -288,
   0,
   -208,
   -94,
   233,
   5,
   243,
   126,
   -47,
   74,
   -342,
   -108,
   157,
   10,
   175,
   46,
   -378,
   180,
   131,
   -162,
   67,
   -13,
   1
  ]
 ]
]
```

## Replay
```js

function minimum(q,M){
 const cf=[(-2)**q];for(let i=1;i<=q;i++)cf.push(cf[i-1]*(q-i+1)/i/(-2));
 let wt=1,maxW=1;for(let i=1;i<=q+3;i++){wt*= (q+i-1)/(2*i);maxW=Math.max(maxW,wt);}
 const B=Math.floor(M*maxW/2**q),R=2*B+1,D=2*M+1,sign=Math.sign(cf[0]),abs=Math.abs(cf[0]);
 const state=Array.from({length:2*M+1},()=>[]), seen=new Map, pred=[], states=[];
 const encode=(cc,d)=>d+','+cc.join(',');
 const k0=encode(Array(q).fill(0),0);
 function add(cc,d,t,i,a){
  let k=encode(cc,d);const j=seen.get(k);
  if(j!==undefined){if(t>states[j][0])return;if(t===states[j][0]){if(i!==j)pred[j].push([i,a]);return;}states[j][0]=t;pred[j]=[[i,a]];state[t].push(j);return;}
  seen.set(k,states.length);state[t].push(states.length);states.push([t,cc,d]);pred.push([[i,a]]);
 }
 for(let z=1;z<=B;z++){const a=abs*z;if(a<=M)add([z*sign,...Array(q-1).fill(0)],a,a,-1,a);}
 let best=null;
 for(let t=0;t<=2*M;t++){for(let j of state[t]){
  let [s,C,d]=states[j];if(t!==s)continue;
  if(encode(C,d)===k0){best=j;continue;}
  const p=(t+d)/2,n=(t-d)/2,w=C.reduce((a,x,k)=>a+cf[k+1]*x,0);
  for(let a0=n-M; a0<=M-p;a0++){
   // candidates have one residue modulo 2^q; skip the others at once
   if(a0===n-M)a0+=((w-a0)%abs+abs)%abs;
   if(a0>M-p)break;
   const z=(a0-w)/cf[0];
   if(Math.abs(z)<=B)add([z,...C.slice(0,-1)],d+a0,t+Math.abs(a0),j,a0);
   a0+=abs-1;
  }
 }if(best!==null)break;}
 let words=[];
 if(best!==null){
  const live=new Set, todo=[best];for(let i of todo)if(!live.has(i)){live.add(i);for(const [j] of pred[i])if(j>=0)todo.push(j);}
  function visit(i,x,mark){if(i<0){words.push(x.reverse());return;}
   if(mark.has(i))throw Error("live cycle");
   for(const [j,a] of pred[i])visit(j,[...x,a],new Set([...mark,i]));}
  visit(best,[],new Set());
  words=words.map(w=>{let s=w.slice();while(s.at(-1)===0)s.pop();return s;});
  words=[...new Map(words.map(w=>[w.join(),w])).values()];
 }
 return {q,M,B,n:states.length,min:best===null?null:states[best][0]/2,num:words.length,words:words.slice(0,40)};
}

for(const [q,M,m] of [[2,9,7],[3,18,18],[4,40,40],[5,160,96],[6,432,188],[7,500,430],[8,1100,861],[9,2300,2216]]){
 const r=minimum(q,M);
 if(r.min!==m||r.num!==1)throw Error("minimum "+q);
 const a=r.words[0].map(BigInt);
 if(a.reduce((s,v)=>s+v,0n))throw Error("balance");
 for(let k=0;k<q;k++)if(a.reduce((s,v,i)=>s+v*BigInt(i)**BigInt(k)*2n**BigInt(i),0n))throw Error("moment");
}
```
