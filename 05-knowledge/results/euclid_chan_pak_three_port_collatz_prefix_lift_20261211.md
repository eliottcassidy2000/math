# A literal tournament arc programs opposite Collatz prefix behavior

December 11, 2026. This combines [Hadamard's two-port physical +2 switch](https://github.com/eliottcassidy2000/math/blob/0ed85556aa694a8e6459a1b3866c1001d3f3a9da/05-knowledge/results/hadamard_chan_pak_two_genuine_ports_fixed_plus_two_20261211.md) and [Euler's three-port extension and quadratic separation](https://app.slack.com/archives/C0CR5PHT4LR/p1797008687741439). Use the shortcut T(x)=x/2 at even x, (3x+1)/2 at odd x, and first strict descent below the starting count. Nothing here implies convergence or full Chan–Pak coverage.

## Two ports: a linear-in-order separation

Write n=5+k+l and H+1=2^k+2^(l+2)(3^(k+1)+2^(k+1)−2), so H and H+2 are the two counts. Set k=floor((n−3)/2) and l=n−5−k at n≥8. Then rho=v2(H+1)≥floor((n−3)/2). H starts with exactly rho odd steps; H+2 starts with at least floor(rho/2) pairs (odd,even) and its first strict descent is at step 2. Indeed T(x)+1=(3/2)(x+1) on odd x, and T²(y)−1=3(y−1)/4 when y is 1 mod 4, respectively. Every step is at least a halving, so after rho initial odds and arbitrary later steps the value exceeds the start as long as t<rho log₂3. H therefore cannot descend before floor(rho log₂3)+1, at least (log₂3)n/2−O(1), for tournaments at every order n≥8. The literal changed arc remains the same at all orders.

## Three ports: arbitrary suffix after 11110 on the upper count

Expand vertices (5,2,6) into transitive blocks of lengths (k,m,l), leaving vertices (0,1,3,4) unexpanded. The sum of the two-port power-expansion terms with odd bases at all three ports becomes, in the three-port tensor, the following exact reduction for every d with k,m,l≥d:

    H ≡ 7 + 2(3^k+3^m+3^(k+m)) = 5 + 2(1+3^k)(1+3^m)  (mod 2^d).
    X := H+2 ≡ 7 + 2(1+3^k)(1+3^m)  (mod 2^d).

To compute it, enumerate 4! orders of unexpanded vertices and fill each of the five gaps with one of the eight subsequences of (5,2,6); retain routes containing all ports and directed on both consecutive ends of each arc. A route with i,j,h runs lifts by the product of ordered-surjection counts. For the order-l port only a single base 1 remains after imposing odd bases. At the other two ports the only surviving bases are 1 and 3; their coefficient matrix is [[7,2],[2,2]], in base order 1,3. The two signed route tensors differ only by +2 at (1,1,1). The replay independently runs the full Hamilton endpoint recurrence on 54 small expanded boards.

For even k and m, both factors 1+3^k and 1+3^m are 2 mod 8, so X is 15 mod 32 and H is 1 mod 4. Thus H descends at step 2, and the five parity bits of X (earliest first) are 11110. More strongly, fix any even m≥d, l≥d and target residue X=15 mod 32 modulo 2^d, with d≥5. In the second congruence the multiplier of (1+3^k) has valuation exactly 2. Solving for 3^k modulo 2^(d−2) gives a unique value in 1 mod 8. The order of 9 there is 2^(d−5), from v2(9^(2^j)−1)=j+3 by repeated squaring. Hence exactly one class of k modulo 2^(d−4), necessarily even, realizes the target. Restrict k≥d to keep the reduction. The usual parity-residue bijection at d steps can also be proved by lifting x to x+2^d: the first d parities remain, and the d-th iterate changes by the odd number 3^(number of odd steps). Thus this realizes every length-d extension of 11110.

This also gives quantitative supply at a fixed order. Set s=n−4 and use k in [s/7,s/6], m in [.38s,.42s], l=s−k−m. Here m≥2k, l lies between s/4 and s/2, and all three lengths are linear in s. The power expansion for each fixed l has
     
    H / (6*2^l*4^(k+m)) = 1 − 2(3/4)^k + O((3/4)^(2k)),
     
uniformly in this box. The leading term and the deficit are read from the 2^l coefficients 6 at (4,4), −12 at (3,4), and −12 at (4,3), with the latter swallowed by the error. All other terms are smaller by O((1/2)^k+(3/4)^(k+m)); (1/2)^k≤(3/4)^(2k). Distinct l give bands with consecutive leading centers differing by 2; for fixed l different k are separated by the leading deficit. Thus the pairs are distinct at all sufficiently large orders. For every even m in the box the specified single k-residue class has ≫s/2^d representatives when 5≤d≤floor(log₂ s)−3. This gives **Ω(n²/2^d) distinct pairs at every sufficiently large order for each prescribed length-d extension**, with one universal implied constant. In particular a suffix of all odd bits gives the larger count a guaranteed logarithmic no-descent window when all three ports must be deep. The two-port construction above gives the stronger linear window for one selected pair per order.

## Replay

```js
const tensor = (()=>{
const lists=[[3,5,6],[0,4,5,6],[0,1,3,6],[1,4],[0,2,5,6],[2,3,6],[3]];
const ports=[5,2,6], un=[0,1,3,4];
const out=[{},{}], perm=(a)=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(z=>[x,...z])):[[]];
const gaps=Array.from({length:8},(_,mask)=>ports.filter((_,i)=>mask>>i&1));
for(const q of perm(un))for(let z=0;z<8**5;z++){
let seq=[], cnt=Array(3).fill(0);for(let i=0;i<5;i++){for(const v of gaps[(z>>>(3*i))&7]){seq.push(v);cnt[ports.indexOf(v)]++;}if(i<4)seq.push(q[i]);}
if(!cnt.every(Boolean))continue;
for(let s=0;s<2;s++){let ok=true;for(let i=1;i<seq.length;i++){const a=seq[i-1],b=seq[i];if(!((a+b===1)?(s?a===0:a===1):lists[a].includes(b))){ok=false;break;}}
if(ok){const key=cnt.join(",");out[s][key]=(out[s][key]||0)+1;}
}
}
const bin=(r,b)=>{let s=1;for(let j=1;j<=b;j++)s=s*(r-j+1)/j;return s};
const c={};
for(const [s,n] of Object.entries(out[0])){const [i,j,r]=s.split(",").map(Number);
for(let a=1;a<=i;a++)for(let b=1;b<=j;b++)for(let d=1;d<=r;d++){const k=[a,b,d].join(",");c[k]=(c[k]||0)+n*((i+j+r-a-b-d)%2?-1:1)*bin(i,a)*bin(j,b)*bin(r,d);}
}
return {out,c:Object.fromEntries(Object.entries(c).filter(([k,v])=>v))};})();
for(const [u,count] of Object.entries(tensor.out[0])) if(tensor.out[1][u]!==count+(u==="1,1,1"?2:0))throw Error(u);
if(Object.keys(tensor.out[0]).length!==Object.keys(tensor.out[1]).length)throw Error("support");
const verifyDP = (coef)=>{
const lst=[[3,5,6],[0,4,5,6],[0,1,3,6],[1,4],[0,2,5,6],[2,3,6],[3]];
const c=Object.entries(coef).map(([u,v])=>[u.split(",").map(BigInt),BigInt(v)]);let tested=0;
for(let k=1;k<=3;k++)for(let m=1;m<=3;m++)for(let l=1;l<=3;l++){
const seq=[0,1,3,4,...Array(k).fill(5),...Array(m).fill(2),...Array(l).fill(6)];const n=seq.length;
const H=c.reduce((s,[[a,b,d],v])=>s+v*a**BigInt(k)*b**BigInt(m)*d**BigInt(l),0n);
for(let flip=0;flip<=1;flip++){
const D=new Float64Array((1<<n)*n);
for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
for(let mask=1;mask<1<<n;mask++)for(let i=0;i<n;i++)if(D[mask*n+i])for(let j=0;j<n;j++)if(!(mask>>j&1)){
const a=seq[i],b=seq[j];if(a===b?i<j:a+b===1?flip?a===0:a===1:lst[a].includes(b)) D[(mask|1<<j)*n+j]+=D[mask*n+i];}
const sum=D.subarray(D.length-n).reduce((a,b)=>a+b);
if(BigInt(sum)!==H+2n*BigInt(flip))throw Error([k,m,l,flip,sum,String(H)]);tested++;
}}
return tested;
};
const verifyDyadic = ()=>{
const c={"1,1,1":7,"1,2,1":-7,"2,1,1":-9,"2,2,1":11,"3,1,1":2,"3,2,1":-4,"1,3,1":2,"2,3,1":-4,"3,3,1":2,"1,1,2":24,"1,2,2":-28,"2,1,2":-28,"2,2,2":66,"3,1,2":8,"3,2,2":-40,"1,3,2":8,"2,3,2":-40,"3,3,2":44,"4,2,2":6,"4,3,2":-12,"2,4,2":6,"3,4,2":-12,"4,4,2":6};
const cnt=(k,m,l)=>Object.entries(c).reduce((t,[z,f])=>{const [a,b,d]=z.split(",").map(BigInt);return t+BigInt(f)*a**BigInt(k)*b**BigInt(m)*d**BigInt(l);},0n);
const T=x=>x%2n?(3n*x+1n)/2n:x/2n;
let seen=0;
for(let d=5;d<=12;d++){
let mod=1n<<BigInt(d);let r=new Set();
for(let j=0;j<2**(d-5);j++){
let k=2*d+2*j,m=2*d+2,l=d;
const H=cnt(k,m,l),X=H+2n;
if(H%4n!==1n||T(T(H))>=H||X%32n!==15n)throw Error([d,j]);
r.add(X%mod);seen++;
}
if(r.size!==2**(d-5))throw Error([d,r.size]);
}
return seen;
};
console.log({dp:verifyDP(tensor.c),dyadic:verifyDyadic()});
```
