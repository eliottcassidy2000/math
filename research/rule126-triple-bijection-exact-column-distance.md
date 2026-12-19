# Optimal Rule 126 triple transport moves only to the right

Use the ordered panel and crossing triple families, with the same named columns 0,…,h−1 at h=2^k, as in the [exact column-change count](https://github.com/eliottcassidy2000/math/blob/6d0e6933c43789f1360e89168bdadd4e88cad0b2/research/rule126-crossing-panel-exact-column-transport.md). Let D_k(s) be crossing count minus ordered panel count, and C_k the common total.

**Every prefix has nonnegative surplus.** Consequently, a bijection from crossing to panel triples can move all displaced triples to the right. One can simultaneously attain the minimum number of changed columns from the earlier result and the minimum total absolute displacement W_k. The latter is

    W_0=W_1=0,    W_(k+2)=6 W_(k+1)+8 W_k+1+(-1)^k.

The limiting mean displacement per triple, as a fraction of panel width, equals

    lim W_k/(2^k C_k) = 2/(4ρ²−1) = 0.0402101917...,  ρ=(3+sqrt(17))/2.

This is the optimum among arbitrary bijections with the original column labels, not a claim about the movement of the separate colored-strip bijection.

## Prefix sign

Write J_k=2C_(k−2) for the midpoint surplus at k≥2. In the first half D_k is nonnegative. The last quarter repeats the previous upper-half profile exactly (delete one leading 1), contributes −J_(k−1) in total, and hence starts at cumulative surplus J_(k−1). The third quarter starts at J_k. In that quarter the earlier sign certificate gives a nonpositive initial segment and then the nonnegative band with high prefix 1011, whose total is 2C_(k−4). The minimum over the third quarter is therefore bounded below by the smaller of J_k and J_(k−1)−2C_(k−4), both nonnegative when k≥4. The last quarter inherits the preceding width's prefix sign. For k≤3 the direct difference lists are empty of discrepancies at k≤1, then (0,2,−2,0), then (0,0,2,4,−4,0,−2,0). This proves the induction.

Match the smaller fiber in each column first, preserving the maximal number of original column names. Then list residual crossing and panel triples in increasing column order. The prefix sign says the ith residual crossing column is no greater than the ith residual panel column. Match in that order. Every rightward pairing contributes exactly its signed displacement; any other bijection has sum of absolute displacements at least that same net displacement. Hence the optimal cost is W_k=−sum_s sD_k(s).

## Exact moment transfer

Use the bit transitions T_0,T_1 and difference terminal vector delta from the [joint carry certificate](https://github.com/eliottcassidy2000/math/blob/6d0e6933c43789f1360e89168bdadd4e88cad0b2/research/rule126-crossing-panel-exact-column-transport.md), acting on row vectors from the right. Put T=T_0+T_1. For length k let X_k be 2^k times the summed row of states, and U_k the sum of the state rows weighted by column s. Appending a new high bit gives

    X_(k+1)=2 X_k T,
    U_(k+1)=U_k T + X_k T_1,
    W_k=−U_k delta.

That is a 34-dimensional integer recurrence. The code below, appended after the earlier carry certificate defines E and delta, checks the homogeneous annihilator (x²−6x−8)(x²−1) on the first 34 outputs of its residual. Cayley–Hamilton proves the annihilation for every k. The first two forced residuals are 2 and 0, yielding 1+(-1)^k at all widths.

```js
function walk(v,bit){
 const out=v.map(()=>0n);
 for(let i=0;i<E.length;i++)for(const [b,j] of E[i])
  if(bit===undefined||b===bit)out[j]+=v[i];
 return out;
}
let X=E.map((_,i)=>i===0?1n:0n), U=E.map(()=>0n), W=[];
for(let k=0;k<38;k++){
 W.push(-U.reduce((a,v,i)=>a+v*delta[i],0n));
 const high=walk(X,1);U=walk(U).map((v,i)=>v+high[i]);
 X=walk(X).map(v=>2n*v);
}
if(String(W.slice(0,4))!=="0,0,2,12")throw Error("base");
for(let j=0;j<34;j++)
 if(W[j+4]-6n*W[j+3]-9n*W[j+2]+6n*W[j+1]+8n*W[j])throw Error("moment");
```

The generating function is 2z²/[(1−z²)(1−6z−8z²)], to be compared with 1/(1−6z−8z²) for the sequence 2^k C_k. Direct column masks through width 2,048 verified nonnegative prefixes and the costs 0,2,12,90,636,4538,32316,230202,1639740,11680058,83198268 starting at width two. Fixed public Rule 126 only.
