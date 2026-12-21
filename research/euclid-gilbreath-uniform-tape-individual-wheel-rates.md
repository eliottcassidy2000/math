# Individual uniform Gilbreath tapes pay four different wheel rates

For the synthetic [fixed-total inner-product gadget](erdos-gilbreath-one-bit-apex-inner-product-budget.md), the [common phase result](euclid-gilbreath-wheel-exponential-rate.md) has logarithmic rate 145/12 per private bit pair. If each tape has its own phase, that product is no longer the right lower bound. Even the four *constant* input choices give different exact rates, proved below. Take n through powers of two, so the construction pads by exactly n blocks.

Write W_n(u,v) for the least dilation admitting a modular starting residue at every prime for the constant tape (u,v)^n. The rate of log W_n(u,v)/n is:

    tape   limiting rate     prime cutoffs p/n for residues 1,7,11,13,17,19,23,29 mod 30
    00     61/8              10,8,4,8,8,5,10,8
    01     111/14             8,10,40/7,8,8,40/7,8,10
    10     1247/168          10,8,40/7,6,20/3,5,10,8
    11     35/4              10,10,8,8,10,8,8,8

Thus even the most expensive of these four uniform tapes pays only 8.75 n in log dilation, versus about 12.08 n for the shared family. This says nothing yet about the optimum or worst case over nonuniform tapes, nor does it assert primality or consecutive-prime realizability.

## Test, exact up to bounded transition offsets

For a tape (u,v) take cumulative sums, excluding the final total 30, of the three blocks (u,v),(1−u,0),(0,1−v); each block has half-gaps (3−2u,2+2v,3,2). Let O be those 12 offsets and L={0,3,5,8,10,13,15,18,20,23,25,28} the padding offsets. Multiplication by 30 inverse modulo p sends each of these to a start with main term t_o p/30, where t_o=−o(p mod30)^(-1) mod30. Normalize the circle to length 30 and put x=n/p. The interval based on t_o runs from t_o to t_o+30x if o occurs only in O, from t_o to t_o+40x if in both, and from t_o+30x to t_o+40x if only in L. All endpoints differ from these ideal endpoints by O(1/p). The two terminal points change endpoints by only O(1/p).

Padding-only intervals really slide; treating them as anchored gives wrong rates. The exact sweep below finds the entire coverage locus for 0<x<1. It is a single upper interval in every displayed case, not an assumption of monotonicity. The cyclic order of endpoints changes only at rational pairwise crossings. No distinct lanes have identical affine endpoints modulo 30; extending a lane shared by O and L is exact, since the padding immediately follows its initial interval. Away from bounded offsets around the crossing thresholds in p, all comparisons keep their sign. If x≥1, the zero lane covers. There are only finitely many crossing bands, each of bounded width in p for fixed n, and their total contribution to log W_n is O(log n). The prime number theorem for the eight reduced classes of modulus 30 then gives the mean cutoff in each row. As checks, direct residue replays for n=32,128,512 give discrepancies only within four of the tabulated cutoffs.

## Reproduce the rational sweep

```js
const D=[1,7,11,13,17,19,23,29], L=[0,3,5,8,10,13,15,18,20,23,25,28];
const mod=x=>(x%30+30)%30, gcd=(a,b)=>b?gcd(b,a%b):a;
function intervals(u,v,r){
  const cum=[0];
  for(const [a,b] of [[u,v],[1-u,0],[0,1-v]])
    for(const h of [3-2*a,2+2*b,3,2])cum.push(cum.at(-1)+h);
  const O=new Set(cum.slice(0,-1)), inv=D.find(k=>mod(k*r)===1);
  const lanes=[...new Set([...O,...L])].map(o=>
    [mod(-o*inv),O.has(o)?0:30,L.includes(o)?40:30]);
  const E=lanes.flatMap(([t,a,b])=>[[t,a],[t,b]]).concat([[0,0]]);
  const roots=new Map([["0/1",[0,1]],["1/1",[1,1]]]);
  for(const [t,a] of E)for(const [s,b] of E)for(let j=-3;j<=3;j++)if(a!==b){
    let p=s-t+30*j,q=a-b;if(q<0){p=-p;q=-q}
    if(p>0&&p<q){const g=gcd(p,q);roots.set(p/g+"/"+q/g,[p/g,q/g]);}
  }
  const P=[...roots.values()].sort(([a,b],[c,d])=>a*d-c*b), hits=[];
  for(let k=0;k<P.length-1;k++){
    const [a,b]=P[k],[c,d]=P[k+1],p=a+c,q=b+d, I=[];
    for(const [t,l,r] of lanes)for(let j=-2;j<=2;j++){
      const A=Math.max(0,t*q+l*p+30*q*j), Z=Math.min(30*q,t*q+r*p+30*q*j);
      if(Z>A)I.push([A,Z]);
    }
    I.sort((a,b)=>a[0]-b[0]);let end=0;
    for(const [a,b] of I){if(a>end)break;end=Math.max(end,b);}
    if(end===30*q){if(hits.length&&hits.at(-1)[1]===k)hits.at(-1)[1]=k+1;
      else hits.push([k,k+1]);}
  }
  return hits.map(([i,j])=>[P[i],P[j]]);
}
for(let u=0;u<2;u++)for(let v=0;v<2;v++)
  console.log(u,v,D.map(r=>intervals(u,v,r)));
```
