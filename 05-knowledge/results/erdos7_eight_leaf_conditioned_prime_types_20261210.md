# Conditioning on two prime placements narrows the eight-leaf frontier

December 10, 2026. In the shallow ternary branch of Erdős #7 with eight live leaves, the [unequal-weight bound](erdos7_shallow_ternary_unequal_slab_products_20261210.md) already requires at least 40 distinct genuinely repeating cofactors. If exactly 40 occur, the number of prime cofactors is now confined to **16 through 21**, rather than 14 through 23. When 5 does not repeat, at the existing frontier of 57 the corresponding interval narrows from 23–29 to **23–28**. These are necessary conditions, not realizations, and they do not increase either total bound.

## Conditioning before taking weighted products

There are two full blocks and one short block, hence six full leaves and two short leaves. Let C_F and C_S be the aggregate composite charges on the two leaf types. For a composite cofactor its allowed allocation is coordinatewise dominated by one of (4,0), (3,1), (1,2), (0,3), times its weight. If W is the sum of the largest available composite weights, (C_F,C_S) is therefore in the downward closure of W times their convex hull. Since (1,2) lies below the segment from (0,3) to (3,1), the upper boundary consists of (0,3)→(3,1)→(4,0), scaled by W.

With weights u and v on individual full and short leaves, the product of the prime survival factors has to be **strictly below**
\[
 (537/2000+C_F/6)^{6u}(537/2000+C_S/2)^{2v}
\]
by applying AM–GM separately within the two types. Its exact maximum on each edge is at an endpoint or at the unique interior zero of its logarithmic derivative. With affine bases A+tD and B+tE and powers e,g that zero is −(eDB+gEA)/((e+g)DE). This is rational; zero total weight is treated as a constant.

Prime placements 0,1,2,3 mean respectively a full-block double, a short-block double, a block of three plus a short singleton, or a block of two plus a full singleton. The four corresponding weighted factors come from the unequal-weight note. These dominate all actual positions for the purposes of lowering survival; a cross between full blocks is dominated by 0. Sort primes by decreasing weight. For each branch of the certificate retain the selected type for the first one or two primes and minimize independently over types only on the other primes. The heaviest permitted prime bank bounds each type factor downward individually, regardless of which prime labels actually occur. The composite bank bounds the right side upward and does not need simultaneous realizability.

At 40 repeats, splits with 15 or 22 primes survive the unconditioned test used here. For each split the seven prefixes 1,2,3,00,01,02,03 exhaust the two heaviest placements. Each prefix is excluded by one small positive integer pair (u,v). Their ability to vary by prefix matters: choosing them only after dropping that discrete information loses these exclusions.

## Rational replay

Start with the helpers and sorted banks through the tail check in the [geometric-mean ledger](erdos7_shallow_ternary_geometric_mean_repeating_budget_20261210.md). Then run:

```js

const C=f(537,2000), one=f(1), inv=([a,b])=>f(b,a);
const div=(a,b)=>mul(a,inv(b)), neg=a=>sub(f(0),a);
const max=(a,b)=>cmp(a,b)>=0n?a:b, min=(a,b)=>cmp(a,b)<=0n?a:b;
function cert(nu,R,no5,a,key,u,v){
 const P=(no5?ps.filter(z=>z.q!==5):ps).slice(0,a), k=nu-2, e=k*u, g=2*v;
 const W=cs.slice(0,R-a).reduce((s,z)=>add(s,z.w),f(0));
 const upper=[[0,3,3,-2],[3,1,1,-1]].map(([x,y,dx,dy])=>{
   const A=add(C,mul(f(x,k),W)), B=add(C,mul(f(y,2),W));
   const D=mul(f(dx,k),W), E=mul(f(dy,2),W);
   const val=t=>mul(pow(add(A,mul(t,D)),e),pow(add(B,mul(t,E)),g));
   let H=max(val(f(0)),val(one));
   if(cmp(W,f(0))>0n){
    const t=div(neg(add(mul(f(e),mul(D,B)),mul(f(g),mul(E,A)))),mul(f(e+g),mul(D,E)));
    if(cmp(t,f(0))>0n&&cmp(t,one)<0n)H=max(H,val(t));
   }
   return H;
 }).reduce(max);
 const lower=P.reduce((l,{w},i)=>{
  const s=sub(one,w), d=sub(one,mul(f(2),w));
  const V=[mul(pow(d,u),pow(s,2*u)),mul(pow(d,v),pow(s,v)),pow(s,3*u+v),pow(s,u+2*v)];
  return mul(l,i<key.length?V[+key[i]]:V.reduce(min));
 },one);
 return cmp(lower,upper)>=0n;
}
const certs=[
 [15,{"1":[1,1],"2":[3,4],"3":[1,1],"00":[3,4],"01":[5,6],"02":[5,7],"03":[1,1]}],
 [22,{"1":[1,1],"2":[3,4],"3":[1,1],"00":[3,4],"01":[4,5],"02":[3,4],"03":[1,1]}]
];
for(const [a,rows] of certs) for(const [key,[u,v]] of Object.entries(rows))
 if(!cert(8,40,false,a,key,u,v))throw Error([a,key,u,v]);

function check(R,no5,lo,hi,u,v){
 for(let a=lo;a<=hi;a++)if(!cert(8,R,no5,a,"",u,v))throw Error([R,a,u,v]);
}
for(const [lo,hi,u,v] of [[0,10,1,1],[11,13,3,4],[14,14,7,9],
 [23,23,7,9],[24,27,3,4],[28,40,1,1]])check(40,false,lo,hi,u,v);
for(const [lo,hi,u,v] of [[0,16,1,1],[17,21,3,4],[22,22,4,5],
 [29,29,7,9],[30,34,3,4],[35,57,1,1]])check(57,true,lo,hi,u,v);

```
